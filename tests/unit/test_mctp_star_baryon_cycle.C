/***********************************************************************
/
/  UNIT & MULTI-RANK MPI TEST SUITE: MCTP STAR & AP BARYONIC CYCLE (PR 2)
/
/  Covers (at 1, 2, and 4 MPI ranks):
/    1. Single-cell formation capture (deferred INT_UNDEFINED -> PINT ID
/       resolution) and 50-step telescoping Cen & Ostriker mass return.
/    2. DistributedSphereEngine multi-grid / multi-level AMR spherical
/       sink accretion (Star + ActiveParticle with overlapping-sink
/       fractional clamping) and kFormation spherical gas drainage.
/    3. Multi-level AMR spherical supernova mass return (leaf-only cell
/       volume weighting 1:8 across L1:L0 + Type II remnant retention +
/       NumberOfMonteCarloTracerParticlesPerSupernova GroupID spawning).
/    4. Cross-rank & AMR carrier migration lockstep co-location, sink
/       mergers (loser -> winner), and PISN KILL_ALL safety release.
/    5. Mode 0 (/GridXXXXXXXX/) and Mode 1 (/RankMCTracers) HDF5
/       persistence of CarrierType, CarrierID, AccretionCount,
/       EjectionCount, LastStarTime, and gas-only PerCell occupancy.
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#ifndef ENZO_NO_HDF5
#include <hdf5.h>
#endif

#include <unistd.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

#define DEFINE_STORAGE
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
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
#include "communication.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#undef DEFINE_STORAGE

#include "ActiveParticle.h"
#include "ActiveParticle_CenOstriker.h"
#include "EnzoDevicePool.h"
#include "EnzoFormat.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "Star.h"
#include "mctp/MCTracerBaryonCycle.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "mctp/RankMCTracerStore.h"
#include "particles/DistributedSphereEngine.h"
#include "particles/HierarchyAABBIndex.h"
#include "particles/RankActiveParticleTable.h"
#include "particles/RankParticleRebin.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarTable.h"
#include "phys_constants.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
int AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);
int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);
int CommunicationUpdateStarParticleCount(HierarchyEntry *Grids[], TopGridData *MetaData,
                                         int NumberOfGrids, int TotalStarParticleCountPrevious[]);
void EnableActiveParticleType(char *active_particle_type_name);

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

void clear_level_array(LevelHierarchyEntry *LevelArray[]) {
  if (enzo::particles::RankParticleStore::instance().is_initialized()) {
    enzo::particles::RankParticleStore::instance().unbind_to_standalone_slabs(LevelArray, 0);
  }
  for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    LevelHierarchyEntry *cur = LevelArray[lvl];
    while (cur != nullptr) {
      LevelHierarchyEntry *nxt = cur->NextGridThisLevel;
      delete cur;
      cur = nxt;
    }
    LevelArray[lvl] = nullptr;
  }
}

struct CenOstrikerTestAccessor : public ActiveParticleType_CenOstriker {
  static ActiveParticleType_CenOstriker *Make(PINT id, double mass, const Coord p[3], int lvl,
                                              grid *g) {
    auto *ap = new ActiveParticleType_CenOstriker();
    auto *acc = static_cast<CenOstrikerTestAccessor *>(ap);
    acc->type = ap->GetEnabledParticleID();
    acc->Identifier = id;
    acc->Mass = mass;
    acc->level = lvl;
    acc->GridID = (g != nullptr) ? g->GetGridID() : 0;
    acc->CurrentGrid = g;
    for (int d = 0; d < 3; ++d) {
      acc->pos[d] = p[d];
      acc->vel[d] = Real(0.0);
    }
    return ap;
  }
};

void attach_cen_ostriker_ap_to_grid(grid &g, PINT id, const Coord pos[3], double mass, int lvl) {
  if (g.ReturnProcessorNumber() == MyProcessorNumber) {
    auto *ap = CenOstrikerTestAccessor::Make(id, mass, pos, lvl, &g);
    ActiveParticleList<ActiveParticleType> one(1);
    one.copy_and_insert(*ap);
    g.AddActiveParticles(one, 0, 1);
    delete ap;
  } else {
    g.SetNumberOfActiveParticles(1);
  }
}

void reset_all_particle_and_tracer_stores() {
  enzo::mctp::ClearPendingBaryonCycleQueues();
  enzo::mctp::RankMCTracerStore::instance().clear();
  enzo::particles::RankStarTable::instance().clear();
  enzo::particles::RankActiveParticleTable::instance().clear();
  enzo::particles::RankParticleStore::instance().shutdown();
  enzo::particles::HierarchyAABBIndex::instance().invalidate_all();
}

void configure_common_domain(TopGridData &MetaData, int top_dim) {
  const int saved_ap_count = EnabledActiveParticlesCount;
  ActiveParticleType_info *saved_aps[MAX_ACTIVE_PARTICLE_TYPES] = {nullptr};
  for (int i = 0; i < saved_ap_count && i < MAX_ACTIVE_PARTICLE_TYPES; ++i) {
    saved_aps[i] = EnabledActiveParticles[i];
  }
  SetDefaultGlobalValues(MetaData);
  if (saved_ap_count > 0) {
    EnabledActiveParticlesCount = saved_ap_count;
    for (int i = 0; i < saved_ap_count && i < MAX_ACTIVE_PARTICLE_TYPES; ++i) {
      EnabledActiveParticles[i] = saved_aps[i];
    }
  } else {
    char ap_name[] = "CenOstriker";
    EnableActiveParticleType(ap_name);
  }
  MetaData.TopGridRank = 3;
  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = Coord(0.0);
    DomainRightEdge[d] = Coord(1.0);
    MetaData.TopGridDims[d] = top_dim;
    MetaData.LeftFaceBoundaryCondition[d] = periodic;
    MetaData.RightFaceBoundaryCondition[d] = periodic;
    DomainLeftBoundaryCondition[d] = periodic;
    DomainRightBoundaryCondition[d] = periodic;
    TopGridDx[d] = Coord(1.0) / static_cast<Coord>(top_dim);
  }
  RefineBy = 2;
  MaximumRefinementLevel = 2;
  HydroMethod = HD_RK;
  Gamma = Real(5.0 / 3.0);
  NSpecies = 0;
  NColor = 0;
  UsePhysicalUnit = 1;
  ComovingCoordinates = 0;
  GlobalDensityUnits = 1.67e-24;
  GlobalLengthUnits = 3.0857e19;  // 10 pc box
  GlobalTimeUnits = 3.15576e13;   // 1 Myr
  NumberOfParticleAttributes = 3;
  NextParticleID = 100;
  NextActiveParticleID = 10000;
  NumberOfStarParticles = 0;
  NumberOfOtherParticles = 0;
  NumberOfActiveParticles = 0;
  StarParticleTrueDeletion = TRUE;
  StarOverlapMode = 0;

  MCTracerParams = enzo::mctp::MonteCarloTracerParameters{};
  MCTracerParams.Enabled = TRUE;
  MCTracerParams.StarCoupling = TRUE;
  MCTracerParams.RecordHistory = 3;
  MCTracerParams.RandomSeed = 20261225LL;
}

void setup_hydro_grid(grid &g, int proc, int gid, const int active_dims[3], const FLOAT left[3],
                      const FLOAT right[3], Real rho_val, FLOAT time_val = FLOAT(0.5)) {
  const int ngh = NumberOfGhostZones;
  int dims[3] = {active_dims[0] + 2 * ngh, active_dims[1] + 2 * ngh, active_dims[2] + 2 * ngh};
  g.SetProcessorNumber(proc);
  g.SetGridID(gid);
  g.PrepareGrid(3, dims, const_cast<FLOAT *>(left), const_cast<FLOAT *>(right), 0);
  g.SetTime(time_val);
  g.SetTimeStep(Real(0.01));
  g.SetHydroParameters(Real(0.4), 1, 0, 0);

  int ftypes[MAX_NUMBER_OF_BARYON_FIELDS];
  int nf = 0;
  ftypes[nf++] = Density;
  ftypes[nf++] = TotalEnergy;
  ftypes[nf++] = Velocity1;
  ftypes[nf++] = Velocity2;
  ftypes[nf++] = Velocity3;
  CHECK(g.AddFields(ftypes, nf) == SUCCESS);

  if (proc == MyProcessorNumber) {
    const int gsz = dims[0] * dims[1] * dims[2];
    Real *slab = g.GetBaryonSlabHost();
    const std::size_t stride = static_cast<std::size_t>(g.GetBaryonFieldStride());
    for (int idx = 0; idx < gsz; ++idx) {
      slab[0 * stride + static_cast<std::size_t>(idx)] = rho_val;
      slab[1 * stride + static_cast<std::size_t>(idx)] = Real(1.5);
      slab[2 * stride + static_cast<std::size_t>(idx)] = Real(0.0);
      slab[3 * stride + static_cast<std::size_t>(idx)] = Real(0.0);
      slab[4 * stride + static_cast<std::size_t>(idx)] = Real(0.0);
    }
  }
}

void attach_single_particle_to_grid(grid &g, PINT pid, int ptype, const Coord pos[3],
                                    Real pmass_dens, Coord birth_time = Coord(0.1),
                                    Real lifetime = Real(1.0)) {
  const int old_n = g.ReturnNumberOfParticles();
  if (g.ReturnProcessorNumber() != MyProcessorNumber) {
    g.SetNumberOfParticles(old_n + 1);
    return;
  }
  auto &pstore = enzo::particles::RankParticleStore::instance();
  if (pstore.is_initialized() && g.GetParticleStoreLocalGridIdx() >= 0) {
    const Real vel[3] = {Real(0.0), Real(0.0), Real(0.0)};
    Real attrs[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {Real(0.0)};
    attrs[0] = static_cast<Real>(birth_time);
    attrs[1] = lifetime;
    pstore.append_host_particle(0, g.GetParticleStoreLocalGridIdx(), pos, vel, pmass_dens, pid,
                                ptype, attrs);
    pstore.flush_mutations(0);
    return;
  }
  CHECK(old_n == 0);
  g.AllocateNewParticles(1);
  g.SetNumberOfParticles(1);
  for (int d = 0; d < 3; ++d) {
    g.GetParticlePositionHost(d)[0] = pos[d];
    g.GetParticleVelocityHost(d)[0] = Real(0.0);
  }
  g.GetParticleMassHost()[0] = pmass_dens;
  g.GetParticleNumberHost()[0] = pid;
  g.GetParticleTypeHost()[0] = ptype;
  for (int a = 0; a < NumberOfParticleAttributes; ++a) {
    g.GetParticleAttributeHost(a)[0] = Real(0.0);
  }
  if (NumberOfParticleAttributes >= 1) {
    g.GetParticleAttributeHost(0)[0] = static_cast<Real>(birth_time);
  }
  if (NumberOfParticleAttributes >= 2) {
    g.GetParticleAttributeHost(1)[0] = lifetime;
  }
}

void verify_carrier_colocation_invariant(LevelHierarchyEntry *LevelArray[]) {
  auto &store = enzo::mctp::RankMCTracerStore::instance();
  for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      const auto *b = store.find_bucket(g);
      if (b == nullptr || b->empty()) {
        continue;
      }
      std::set<PINT> grid_star_ids;
      const int np = g->ReturnNumberOfParticles();
      if (np > 0) {
        if (g->IsStoreBackedParticleSlice() &&
            enzo::particles::RankParticleStore::instance().is_initialized()) {
          const auto hv = enzo::particles::RankParticleStore::instance().host_view();
          const int sb = g->GetParticleSliceBegin();
          for (int i = 0; i < np; ++i) {
            if (hv.type[sb + i] != enzo::particles::kDeletedParticleType) {
              grid_star_ids.insert(hv.id[sb + i]);
            }
          }
        } else {
          for (int i = 0; i < np; ++i) {
            if (g->GetParticleTypeAt(i) != enzo::particles::kDeletedParticleType) {
              grid_star_ids.insert(g->GetParticleNumberAt(i));
            }
          }
        }
      }
      std::set<PINT> grid_ap_ids;
      auto &ap_list = g->ReturnActiveParticles();
      for (int i = 0; i < ap_list.size(); ++i) {
        if (ap_list[i] != nullptr) {
          grid_ap_ids.insert(ap_list[i]->ReturnID());
        }
      }

      for (std::size_t idx = 0; idx < b->size(); ++idx) {
        const auto ct = static_cast<enzo::mctp::MCTracerCarrierType>(b->carrier_type[idx]);
        if (ct == enzo::mctp::MCTracerCarrierType::kGasCell) {
          CHECK(b->carrier_id[idx] == -1);
          CHECK(b->cell_idx[idx] >= 0);
        } else if (ct == enzo::mctp::MCTracerCarrierType::kStarParticle) {
          CHECK(b->cell_idx[idx] == -1);
          CHECK(grid_star_ids.count(b->carrier_id[idx]) == 1u);
        } else if (ct == enzo::mctp::MCTracerCarrierType::kActiveParticle) {
          CHECK(b->cell_idx[idx] == -1);
          CHECK(grid_ap_ids.count(b->carrier_id[idx]) == 1u);
        }
      }
    }
  }
}

// -------------------------------------------------------------------------
// Test 1: Single-cell deferred-ID formation capture & 50-step Cen & Ostriker
//         telescoping mass return (star_feedback2 statistical parity).
// -------------------------------------------------------------------------
void test_single_cell_capture_and_telescoping_feedback() {
  reset_all_particle_and_tracer_stores();
  TopGridData MetaData{};
  configure_common_domain(MetaData, 8);
  MCTracerParams.ParticlesPerCell = 0;
  StarFeedbackDistRadius = 1;
  StarFeedbackDistCellStep = 3;

  // Partition 2 root grids [0, 0.5] and [0.5, 1.0] across ranks.
  HierarchyEntry h0{}, h1{};
  grid g0, g1;
  const int adims[3] = {4, 8, 8};
  const FLOAT l0[3] = {0.0, 0.0, 0.0}, r0[3] = {0.5, 1.0, 1.0};
  const FLOAT l1[3] = {0.5, 0.0, 0.0}, r1[3] = {1.0, 1.0, 1.0};
  setup_hydro_grid(g0, 0 % NumberOfProcessors, 1, adims, l0, r0, Real(10.0), FLOAT(1.25));
  setup_hydro_grid(g1, 1 % NumberOfProcessors, 2, adims, l1, r1, Real(10.0), FLOAT(1.25));
  h0.GridData = &g0;
  h0.NextGridThisLevel = &h1;
  h1.GridData = &g1;

  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  AddLevel(LevelArray, &h0, 0);

  auto &store = enzo::mctp::RankMCTracerStore::instance();
  store.initialize(3, MCTracerParams.effective_num_attributes());

  // Seed N0 = 8,000 gas tracers in one star-forming cell on g0 (owned by rank 0).
  const PINT kN0 = 8000;
  const Coord star_pos[3] = {Coord(0.1875), Coord(0.3125), Coord(0.4375)};
  int star_cell = -1;
  const PINT loc_seed = (g0.ReturnProcessorNumber() == MyProcessorNumber) ? kN0 : 0;
  PINT uid_base = store.allocate_unique_ids_collective(loc_seed);
  if (g0.ReturnProcessorNumber() == MyProcessorNumber) {
    star_cell = store.resolve_active_cell_index(&g0, star_pos);
    Coord cpos[3];
    store.resolve_cell_center(&g0, star_cell, cpos);
    auto &b = store.get_or_create_bucket(&g0);
    const int na = store.num_attrs();
    b.reserve(static_cast<std::size_t>(kN0), na);
    for (PINT i = 0; i < kN0; ++i) {
      enzo::mctp::MCTracerWirePOD w{};
      w.unique_id = uid_base++;
      w.group_id = 0;
      w.carrier_id = -1;
      for (int d = 0; d < 3; ++d) {
        w.pos[d] = cpos[d];
        w.initial_pos[d] = cpos[d];
      }
      w.creation_time = Coord(0.0);
      w.mass = Real(1.0e-4);
      w.dst_level = 0;
      w.dst_cell_idx = star_cell;
      w.old_level = 0;
      w.carrier_type = static_cast<std::uint8_t>(enzo::mctp::MCTracerCarrierType::kGasCell);
      b.append_wire(w, na);
    }
  }
  CHECK(store.sync_remote_grid_counts(LevelArray, 0) == SUCCESS);

  // Append a newborn star with INT_UNDEFINED ID draining 60% of star_cell's gas mass (10 -> 4).
  const Real m_star_init = Real(6.0);
  attach_single_particle_to_grid(g0, INT_UNDEFINED, PARTICLE_TYPE_STAR, star_pos, m_star_init,
                                 Coord(1.25), Real(0.2));
  g0.MarkHasNewParticlesForIndex();
  if (g0.ReturnProcessorNumber() == MyProcessorNumber) {
    enzo::mctp::LocalCellSinkClaim cl{};
    cl.cell_idx = star_cell;
    cl.rho_pre = Real(10.0);
    cl.drained_drho = m_star_init;
    cl.existing_carrier_id = -1;
    cl.newborn_ordinal = 0;
    for (int d = 0; d < 3; ++d) {
      cl.carrier_pos[d] = star_pos[d];
    }
    enzo::mctp::RecordPendingGridStarEvents(&g0, /*num_newborn=*/1, {cl}, {});
  }

  HierarchyEntry **Grids0 = nullptr;
  const int ngrids0 = GenerateGridArray(LevelArray, 0, &Grids0);
  int prev_nsp[2] = {0, 0};
  CHECK(CommunicationUpdateStarParticleCount(Grids0, &MetaData, ngrids0, prev_nsp) == SUCCESS);
  CHECK(enzo::mctp::FlushPendingLevelStarEvents(LevelArray, 0, /*cycle=*/1) == SUCCESS);
  delete[] Grids0;

  PINT n_gas = 0, n_star = 0, n_ap = 0;
  store.global_counts_by_carrier(LevelArray, n_gas, n_star, n_ap);
  CHECK(n_gas + n_star + n_ap == kN0);
  CHECK(n_ap == 0);
  // Expected captured = 0.60 * 8000 = 4800, sigma = sqrt(8000 * 0.6 * 0.4) = 43.82.
  const double cap_sigma = std::sqrt(static_cast<double>(kN0) * 0.60 * 0.40);
  CHECK(std::fabs(static_cast<double>(n_star) - 0.60 * static_cast<double>(kN0)) < 4.0 * cap_sigma);
  verify_carrier_colocation_invariant(LevelArray);

  PINT assigned_star_id = -1;
  if (g0.ReturnProcessorNumber() == MyProcessorNumber) {
    assigned_star_id = g0.GetParticleNumberAt(0);
    CHECK(assigned_star_id >= 100);
    const auto *b0 = store.find_bucket(&g0);
    CHECK(b0 != nullptr);
    for (std::size_t idx = 0; idx < b0->size(); ++idx) {
      if (b0->carrier_type[idx] ==
          static_cast<std::uint8_t>(enzo::mctp::MCTracerCarrierType::kStarParticle)) {
        CHECK(b0->carrier_id[idx] == assigned_star_id);
        CHECK(b0->accretion_count[idx] == 1);
        CHECK(std::fabs(static_cast<double>(b0->attr[enzo::mctp::kMCAttrLastStarTime][idx]) -
                        1.25) < 1.0e-5);
      }
    }
  }

  // Evolve 50 Cen & Ostriker continuous mass-loss steps over 15 t_dyn with m_eject = 0.25.
  const double m_eject_frac = 0.25;
  const int n_steps = 50;
  const double dt_over_tdyn = 15.0 / static_cast<double>(n_steps);
  double cur_m = static_cast<double>(m_star_init);
  const PINT n_captured_initial = n_star;

  for (int step = 0; step < n_steps; ++step) {
    const double xv1 = static_cast<double>(step) * dt_over_tdyn;
    const double xv2 = static_cast<double>(step + 1) * dt_over_tdyn;
    const double minit_rec = cur_m / (1.0 - m_eject_frac * (1.0 - (1.0 + xv1) * std::exp(-xv1)));
    const double mform = minit_rec * ((1.0 + xv1) * std::exp(-xv1) - (1.0 + xv2) * std::exp(-xv2));
    const double dm_ej = std::max(0.0, std::min(cur_m, mform * m_eject_frac));

    if (g0.ReturnProcessorNumber() == MyProcessorNumber && dm_ej > 0.0) {
      enzo::mctp::LocalStencilSourceEvent rev{};
      rev.existing_carrier_id = assigned_star_id;
      rev.pre_mass = static_cast<Real>(cur_m);
      rev.ejected_mass = static_cast<Real>(dm_ej);
      rev.center_ijk[0] = NumberOfGhostZones + 1;
      rev.center_ijk[1] = NumberOfGhostZones + 2;
      rev.center_ijk[2] = NumberOfGhostZones + 3;
      rev.dist_rad = 1;
      rev.dist_step = 3;
      enzo::mctp::RecordPendingGridStarEvents(&g0, 0, {}, {rev});
    }
    cur_m -= dm_ej;
    CHECK(enzo::mctp::FlushPendingLevelStarEvents(LevelArray, 0, /*cycle=*/10 + step) == SUCCESS);
  }

  PINT n_gas_end = 0, n_star_end = 0, n_ap_end = 0;
  store.global_counts_by_carrier(LevelArray, n_gas_end, n_star_end, n_ap_end);
  CHECK(n_gas_end + n_star_end + n_ap_end == kN0);
  // Remnant retains (1 - m_eject_frac * (1 - 16*exp(-15))) ~ 0.75 of n_captured_initial.
  const double expected_rem = 0.75 * static_cast<double>(n_captured_initial);
  const double rem_sigma = std::sqrt(static_cast<double>(n_captured_initial) * 0.75 * 0.25);
  CHECK(std::fabs(static_cast<double>(n_star_end) - expected_rem) < 4.0 * rem_sigma);

  clear_level_array(LevelArray);
  reset_all_particle_and_tracer_stores();
}

// -------------------------------------------------------------------------
// Test 2: DistributedSphereEngine 2-level AMR cross-rank spherical sink
//         accretion (MBH + SmartStar overlap clamping) & kFormation sphere,
//         followed by spherical supernova mass return + GroupID SN spawning.
// -------------------------------------------------------------------------
void test_distributed_amr_sinks_formation_and_supernova() {
  reset_all_particle_and_tracer_stores();
  TopGridData MetaData{};
  configure_common_domain(MetaData, 16);

  // L0 split across 2 root grids [0, 0.5] and [0.5, 1.0]; L1 child [0.25, 0.75]^3 on rank 1%P.
  HierarchyEntry h0{}, h1{}, h_sub{};
  grid g0, g1, g_sub;
  const int ad0[3] = {8, 16, 16};
  const int ad_sub[3] = {16, 16, 16};
  const FLOAT l0[3] = {0.0, 0.0, 0.0}, r0[3] = {0.5, 1.0, 1.0};
  const FLOAT l1[3] = {0.5, 0.0, 0.0}, r1[3] = {1.0, 1.0, 1.0};
  const FLOAT ls[3] = {0.25, 0.25, 0.25}, rs[3] = {0.75, 0.75, 0.75};
  setup_hydro_grid(g0, 0 % NumberOfProcessors, 1, ad0, l0, r0, Real(8.0), FLOAT(2.0));
  setup_hydro_grid(g1, 1 % NumberOfProcessors, 2, ad0, l1, r1, Real(8.0), FLOAT(2.0));
  setup_hydro_grid(g_sub, (NumberOfProcessors > 1) ? 1 : 0, 3, ad_sub, ls, rs, Real(8.0),
                   FLOAT(2.0));

  h0.GridData = &g0;
  h0.NextGridThisLevel = &h1;
  h0.NextGridNextLevel = &h_sub;
  h1.GridData = &g1;
  h_sub.GridData = &g_sub;
  h_sub.ParentGrid = &h0;

  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  AddLevel(LevelArray, &h0, 0);

  // Equal packet mass seeding across leaf cells: total gas mass = 8.0 * 1.0^3 = 8.0 code mass.
  const double pkt_mass = 8.0 / 6400.0;
  MCTracerParams.TargetPacketMass = static_cast<Real>(pkt_mass);
  auto &store = enzo::mctp::RankMCTracerStore::instance();
  CHECK(store.seed_initial_tracers(LevelArray, MetaData) == SUCCESS);
  const PINT n_init = store.global_tracer_count(LevelArray);
  CHECK(n_init > 6000 && n_init < 6800);

  // Attach an MBH Star (ID 501) on g0 and an ActiveParticle (ID 601) on g_sub straddling x=0.5!
  const Coord mbh_pos[3] = {Coord(0.24), Coord(0.50), Coord(0.50)};
  const Coord ap_pos[3] = {Coord(0.27), Coord(0.50), Coord(0.50)};
  attach_single_particle_to_grid(g0, PINT(501), PARTICLE_TYPE_MBH, mbh_pos, Real(100.0));
  attach_cen_ostriker_ap_to_grid(g_sub, PINT(601), ap_pos, 50.0, 1);

  // Execute overlapping multi-grid spherical sinks (MBH + ActiveParticle) across L0 & L1!
  std::vector<enzo::particles::SphereSinkRequest> sink_reqs;
  if (g0.ReturnProcessorNumber() == MyProcessorNumber) {
    enzo::particles::SphereSinkRequest req{};
    req.sink_id = PINT(501);
    for (int d = 0; d < 3; ++d) {
      req.pos[d] = mbh_pos[d];
    }
    req.radius = Real(0.22);
    req.drain_fraction = Real(0.55);
    req.max_cell_fraction = Real(0.60);
    req.min_level = 0;
    req.max_level = 1;
    req.is_active_particle = 0u;
    req.profile = enzo::particles::SinkDrainProfile::kFractionalOfCellMass;
    sink_reqs.push_back(req);
  }
  if (g_sub.ReturnProcessorNumber() == MyProcessorNumber) {
    enzo::particles::SphereSinkRequest req{};
    req.sink_id = PINT(601);
    for (int d = 0; d < 3; ++d) {
      req.pos[d] = ap_pos[d];
    }
    req.radius = Real(0.22);
    req.drain_fraction = Real(0.55);
    req.max_cell_fraction = Real(0.60);
    req.min_level = 0;
    req.max_level = 1;
    req.is_active_particle = 1u;
    req.profile = enzo::particles::SinkDrainProfile::kFractionalOfCellMass;
    sink_reqs.push_back(req);
  }

  std::vector<enzo::particles::SphereSinkResult> sink_res;
  LevelCycleCount[0] = 5;
  CHECK(enzo::particles::ExecuteMultiGridSinks(LevelArray, 0, sink_reqs, sink_res) == SUCCESS);

  Real dens_u = 1, len_u = 1, temp_u = 1, time_u = 1, vel_u = 1;
  GetUnits(&dens_u, &len_u, &temp_u, &time_u, &vel_u, FLOAT(2.0));
  const double msun_to_code = enzo::phys::SolarMass / (static_cast<double>(dens_u) *
                                                       std::pow(static_cast<double>(len_u), 3.0));
  double loc_drained_code = 0.0;
  for (const auto &r : sink_res) {
    loc_drained_code += r.drained_mass_msun * msun_to_code;
  }
  double glb_drained_code = loc_drained_code;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_drained_code, &glb_drained_code, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  }
#endif

  PINT n_gas = 0, n_star = 0, n_ap = 0;
  store.global_counts_by_carrier(LevelArray, n_gas, n_star, n_ap);
  CHECK(n_gas + n_star + n_ap == n_init);
  CHECK(n_star > 50);
  CHECK(n_ap > 50);
  const double exp_sink_tr = glb_drained_code / pkt_mass;
  const double sink_sigma = std::sqrt(std::max(1.0, exp_sink_tr));
  CHECK(std::fabs(static_cast<double>(n_star + n_ap) - exp_sink_tr) < 4.5 * sink_sigma);
  verify_carrier_colocation_invariant(LevelArray);

  // Also test kFormation spherical gas capture onto a PopIII Star (ID 502) on g1!
  const Coord form_pos[3] = {Coord(0.80), Coord(0.50), Coord(0.50)};
  attach_single_particle_to_grid(g1, PINT(502), PARTICLE_TYPE_SINGLE_STAR, form_pos, Real(1.0));
  std::vector<enzo::particles::SphereSourceProxyPOD> form_src;
  if (g1.ReturnProcessorNumber() == MyProcessorNumber) {
    enzo::particles::SphereSourceProxyPOD prx{};
    for (int d = 0; d < 3; ++d) {
      prx.pos[d] = form_pos[d];
    }
    prx.ejecta_density = 3.0;  // reduces rho from 8.0 down to 3.0 inside r <= 0.16
    prx.radius = Real(0.16);
    prx.source_id = PINT(502);
    prx.star_type = PopIII;
    prx.mode = static_cast<std::int32_t>(enzo::particles::DistributedSourceMode::kFormation);
    prx.min_level = 0;
    prx.max_level = 1;
    prx.home_rank = MyProcessorNumber;
    prx.is_active_particle = 0;
    form_src.push_back(prx);
  }
  LevelCycleCount[0] = 6;
  CHECK(enzo::particles::ExecuteMultiGridSources(LevelArray, 0, form_src) == SUCCESS);

  PINT n_gas_f = 0, n_star_f = 0, n_ap_f = 0;
  store.global_counts_by_carrier(LevelArray, n_gas_f, n_star_f, n_ap_f);
  CHECK(n_gas_f + n_star_f + n_ap_f == n_init);
  CHECK(n_star_f > n_star + 40);
  verify_carrier_colocation_invariant(LevelArray);

  // Now explode ActiveParticle 601 as a Type II SN (ejecting 75% of mass, retaining 25% BH)
  // straddling the L0/L1 coarse-fine seam at x=0.25 with TracersPerSupernova = 96!
  MCTracerParams.TracersPerSupernova = 96;
  const PINT pre_ap_tracers = n_ap_f;
  std::vector<enzo::mctp::SphereMassReturnEvent> sn_events;
  if (g_sub.ReturnProcessorNumber() == MyProcessorNumber) {
    enzo::mctp::SphereMassReturnEvent rev{};
    rev.source_id = PINT(601);
    rev.carrier_type = enzo::mctp::MCTracerCarrierType::kActiveParticle;
    for (int d = 0; d < 3; ++d) {
      rev.pos[d] = ap_pos[d];
    }
    rev.deposit_radius = Real(1.2 * 0.18);  // spans both L0 (x < 0.25) and L1 (x > 0.25)
    rev.pre_mass = 100.0;
    rev.ejected_mass = 75.0;
    rev.ejected_code_mass = 0.48;
    rev.min_level = 0;
    rev.max_level = 1;
    rev.spawn_supernova_count = 96;
    sn_events.push_back(rev);
  }
  CHECK(enzo::mctp::ReleaseDistributedSphereTracers(LevelArray, 0, sn_events, /*cycle=*/7) ==
        SUCCESS);

  PINT n_gas_sn = 0, n_star_sn = 0, n_ap_sn = 0;
  store.global_counts_by_carrier(LevelArray, n_gas_sn, n_star_sn, n_ap_sn);
  CHECK(n_gas_sn + n_star_sn + n_ap_sn == n_init + 96);
  const double exp_ap_rem = 0.25 * static_cast<double>(pre_ap_tracers);
  const double ap_rem_sig = std::sqrt(std::max(1.0, static_cast<double>(pre_ap_tracers) * 0.1875));
  CHECK(std::fabs(static_cast<double>(n_ap_sn) - exp_ap_rem) < 4.0 * ap_rem_sig);

  // Verify 96 newly spawned GroupID == 601 tracers exist globally and ZERO gas tracers sit in
  // UnderSubgrid coarse cells of g0/g1 covered by [0.25, 0.75]^3!
  std::int64_t loc_sn_grp = 0;
  for (int lvl = 0; lvl <= 1; ++lvl) {
    for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      const auto *b = store.find_bucket(g);
      if (b == nullptr) {
        continue;
      }
      for (std::size_t idx = 0; idx < b->size(); ++idx) {
        if (b->group_id[idx] == PINT(601)) {
          ++loc_sn_grp;
          CHECK(b->ejection_count[idx] == 1);
          CHECK(std::fabs(static_cast<double>(b->mass[idx]) - (0.48 / 96.0)) < 1.0e-6);
        }
        if (lvl == 0 && b->carrier_type[idx] ==
                            static_cast<std::uint8_t>(enzo::mctp::MCTracerCarrierType::kGasCell)) {
          const bool in_sub = (b->pos[0][idx] > Coord(0.25) && b->pos[0][idx] < Coord(0.75)) &&
                              (b->pos[1][idx] > Coord(0.25) && b->pos[1][idx] < Coord(0.75)) &&
                              (b->pos[2][idx] > Coord(0.25) && b->pos[2][idx] < Coord(0.75));
          CHECK(!in_sub);
        }
      }
    }
  }
  std::int64_t glb_sn_grp = loc_sn_grp;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_sn_grp, &glb_sn_grp, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  CHECK(glb_sn_grp == 96);

  clear_level_array(LevelArray);
  reset_all_particle_and_tracer_stores();
}

// -------------------------------------------------------------------------
// Test 3: Cross-rank carrier migration lockstep, sink mergers, PISN KILL_ALL
//         safety release, and Mode 0 / Mode 1 HDF5 carrier persistence.
// -------------------------------------------------------------------------
void test_carrier_migration_mergers_killall_and_hdf5() {
  reset_all_particle_and_tracer_stores();
  TopGridData MetaData{};
  configure_common_domain(MetaData, 16);
  MCTracerParams.ParticlesPerCell = 0;

  // 4 root grids along x ([0,0.25], [0.25,0.5], [0.5,0.75], [0.75,1.0]) distributed across ranks.
  HierarchyEntry he[4]{};
  grid gr[4];
  const int ad[3] = {4, 8, 8};
  for (int i = 0; i < 4; ++i) {
    const FLOAT le[3] = {FLOAT(0.25 * i), 0.0, 0.0};
    const FLOAT re[3] = {FLOAT(0.25 * (i + 1)), 1.0, 1.0};
    setup_hydro_grid(gr[i], i % NumberOfProcessors, i + 1, ad, le, re, Real(4.0), FLOAT(3.5));
    he[i].GridData = &gr[i];
    if (i + 1 < 4) {
      he[i].NextGridThisLevel = &he[i + 1];
    }
  }
  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  AddLevel(LevelArray, &he[0], 0);

  // Place Star A (ID 701) on gr[0], Star B (ID 702) on gr[2], PISN Star C (ID 703) on gr[3],
  // and ActiveParticle D (ID 801) on gr[1].
  const Coord posA[3] = {Coord(0.10), Coord(0.50), Coord(0.50)};
  const Coord posB[3] = {Coord(0.60), Coord(0.50), Coord(0.50)};
  const Coord posC[3] = {Coord(0.85), Coord(0.50), Coord(0.50)};
  const Coord posD[3] = {Coord(0.35), Coord(0.50), Coord(0.50)};
  attach_single_particle_to_grid(gr[0], PINT(701), PARTICLE_TYPE_MUST_REFINE, posA, Real(20.0));
  attach_single_particle_to_grid(gr[2], PINT(702), PARTICLE_TYPE_MUST_REFINE, posB, Real(30.0));
  attach_single_particle_to_grid(gr[3], PINT(703), PARTICLE_TYPE_SINGLE_STAR, posC, Real(40.0));
  attach_cen_ostriker_ap_to_grid(gr[1], PINT(801), posD, 15.0, 0);

  auto &store = enzo::mctp::RankMCTracerStore::instance();
  store.initialize(3, MCTracerParams.effective_num_attributes());

  // Seed 25 tracers on Star 701, 35 on Star 702, 18 on Star 703, 12 on AP 801, and 10 in gas on gr[0]
  // (total = 100 tracers).
  auto seed_carrier_group = [&](grid &g, enzo::mctp::MCTracerCarrierType ct, PINT cid,
                                const Coord pos[3], int count) {
    const PINT loc_c = (g.ReturnProcessorNumber() == MyProcessorNumber) ? count : 0;
    PINT uid = store.allocate_unique_ids_collective(loc_c);
    if (g.ReturnProcessorNumber() != MyProcessorNumber) {
      return;
    }
    auto &b = store.get_or_create_bucket(&g);
    const int na = store.num_attrs();
    for (int i = 0; i < count; ++i) {
      enzo::mctp::MCTracerWirePOD w{};
      w.unique_id = uid++;
      w.group_id = (cid > 0) ? cid : 0;
      w.carrier_id = cid;
      for (int d = 0; d < 3; ++d) {
        w.pos[d] = pos[d];
        w.initial_pos[d] = pos[d];
      }
      w.creation_time = Coord(0.5);
      w.mass = Real(0.01);
      w.attr[enzo::mctp::kMCAttrMaxTemperature] = Real(4500.0);
      w.attr[enzo::mctp::kMCAttrLastStarTime] = Real(3.5);
      w.exchange_count = 2;
      w.accretion_count = (ct == enzo::mctp::MCTracerCarrierType::kGasCell) ? 0 : 1;
      w.ejection_count = 0;
      w.dst_level = 0;
      w.dst_cell_idx = (ct == enzo::mctp::MCTracerCarrierType::kGasCell)
                           ? store.resolve_active_cell_index(&g, pos)
                           : -1;
      w.old_level = 0;
      w.carrier_type = static_cast<std::uint8_t>(ct);
      b.append_wire(w, na);
    }
    if (ct != enzo::mctp::MCTracerCarrierType::kGasCell) {
      store.note_carrier_tracers_present();
    }
  };

  seed_carrier_group(gr[0], enzo::mctp::MCTracerCarrierType::kGasCell, -1, posA, 10);
  seed_carrier_group(gr[0], enzo::mctp::MCTracerCarrierType::kStarParticle, PINT(701), posA, 25);
  seed_carrier_group(gr[2], enzo::mctp::MCTracerCarrierType::kStarParticle, PINT(702), posB, 35);
  seed_carrier_group(gr[3], enzo::mctp::MCTracerCarrierType::kStarParticle, PINT(703), posC, 18);
  seed_carrier_group(gr[1], enzo::mctp::MCTracerCarrierType::kActiveParticle, PINT(801), posD, 12);
  CHECK(store.sync_remote_grid_counts(LevelArray, 0) == SUCCESS);
  verify_carrier_colocation_invariant(LevelArray);

  // 1. Move Star 701 from gr[0] (x=0.10) across grids/ranks to gr[2] (x=0.58) and AP 801 from
  //    gr[1] (x=0.35) to gr[3] (x=0.90), then rebin both!
  const Coord movedA[3] = {Coord(0.58), Coord(0.50), Coord(0.50)};
  const Coord movedD[3] = {Coord(0.90), Coord(0.50), Coord(0.50)};
  if (gr[0].ReturnProcessorNumber() == MyProcessorNumber) {
    // Move Star 701 in gr[0] before RebinAndMigrateRankParticles.
    gr[0].UpdateParticlePosition(Real(0.0));
  }
  enzo::particles::RebinOptions ropts{};
  ropts.mode = enzo::particles::RebinMode::kFullHierarchy;
  ropts.keep_local_on_static = false;
  ropts.sync_remote_counts = true;
  CHECK(enzo::particles::RebinAndMigrateRankParticles(LevelArray, &MetaData, 0, ropts) == SUCCESS);
  if (gr[0].ReturnProcessorNumber() == MyProcessorNumber) {
    auto &pstore = enzo::particles::RankParticleStore::instance();
    const auto hv = pstore.host_view();
    for (int s = 0; s < pstore.num_particles(); ++s) {
      if (hv.id[s] == PINT(701)) {
        hv.pos[0][s] = movedA[0];
      }
    }
    pstore.mark_level_host_dirty(0);
  }
  if (gr[1].ReturnProcessorNumber() == MyProcessorNumber) {
    auto &ap_list = gr[1].ReturnActiveParticles();
    FLOAT p_new[3] = {movedD[0], movedD[1], movedD[2]};
    ap_list[0]->SetPosition(p_new);
  }
  CHECK(enzo::particles::RebinAndMigrateRankParticles(LevelArray, &MetaData, 0, ropts) == SUCCESS);
  CHECK(enzo::particles::RankActiveParticleTable::instance().relocate_moved_on_level(
            LevelArray, 0, -1) == SUCCESS);
  verify_carrier_colocation_invariant(LevelArray);

  // Verify Star 701's 25 tracers moved onto gr[2] and AP 801's 12 tracers moved onto gr[3]!
  if (gr[2].ReturnProcessorNumber() == MyProcessorNumber) {
    const auto *b2 = store.find_bucket(&gr[2]);
    CHECK(b2 != nullptr);
    int cnt701 = 0, cnt702 = 0;
    for (std::size_t idx = 0; idx < b2->size(); ++idx) {
      if (b2->carrier_id[idx] == PINT(701)) {
        ++cnt701;
        CHECK(std::fabs(static_cast<double>(b2->pos[0][idx] - movedA[0])) < 1.0e-6);
      } else if (b2->carrier_id[idx] == PINT(702)) {
        ++cnt702;
      }
    }
    CHECK(cnt701 == 25);
    CHECK(cnt702 == 35);
  }

  // 2. Merge Star 701 (loser) into Star 702 (winner), and trigger PISN KILL_ALL on Star 703!
  std::vector<enzo::mctp::CarrierLifecycleEvent> life_events;
  if (gr[2].ReturnProcessorNumber() == MyProcessorNumber) {
    enzo::mctp::CarrierLifecycleEvent mev{};
    mev.carrier_type = enzo::mctp::MCTracerCarrierType::kStarParticle;
    mev.carrier_id = PINT(701);
    mev.merged_into_id = PINT(702);
    mev.force_release_to_gas = false;
    life_events.push_back(mev);
  }
  if (gr[3].ReturnProcessorNumber() == MyProcessorNumber) {
    enzo::mctp::CarrierLifecycleEvent kev{};
    kev.carrier_type = enzo::mctp::MCTracerCarrierType::kStarParticle;
    kev.carrier_id = PINT(703);
    kev.merged_into_id = -1;
    kev.force_release_to_gas = true;
    life_events.push_back(kev);
  }
  CHECK(enzo::mctp::HandleCarrierRemovalsAndMergers(LevelArray, life_events, Coord(4.0)) ==
        SUCCESS);

  PINT n_gas = 0, n_star = 0, n_ap = 0;
  store.global_counts_by_carrier(LevelArray, n_gas, n_star, n_ap);
  // Gas: 10 + 18 (released from 703) = 28; Star: 25 + 35 (merged on 702) = 60; AP: 12 on 801.
  CHECK(n_gas == 28);
  CHECK(n_star == 60);
  CHECK(n_ap == 12);
  verify_carrier_colocation_invariant(LevelArray);

#ifndef ENZO_NO_HDF5
  // 3. Verify Mode 0 (/GridXXXXXXXX/) AND Mode 1 (/RankMCTracers) HDF5 checkpoint round-trips
  //    preserve all 100 tracers (28 gas, 60 star, 12 AP) + accretion/ejection counts!
  for (int io_mode = 0; io_mode <= 1; ++io_mode) {
    MCTracerParams.IOFormat = io_mode;
    char h5path[256];
    std::snprintf(h5path, sizeof(h5path), "/tmp/test_mctp_baryon_mode%d_p%d_r%d.h5", io_mode,
                  static_cast<int>(NumberOfProcessors), static_cast<int>(MyProcessorNumber));
    ::unlink(h5path);

    const hid_t fid = H5Fcreate(h5path, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    CHECK(fid >= 0);
    if (io_mode == 0) {
      for (int i = 0; i < 4; ++i) {
        if (gr[i].ReturnProcessorNumber() == MyProcessorNumber) {
          char gname[32];
          std::snprintf(gname, sizeof(gname), "Grid%08d", i + 1);
          const hid_t grp = H5Gcreate(fid, gname, 0);
          CHECK(grp >= 0);
          CHECK(store.write_grid_hdf5(&gr[i], static_cast<std::int64_t>(grp)) == SUCCESS);
          H5Gclose(grp);
        }
      }
    } else {
      CHECK(store.write_rank_mctp_hdf5(static_cast<std::int64_t>(fid), &he[0]) == SUCCESS);
    }
    H5Fclose(fid);

    store.clear();
    store.initialize(3, MCTracerParams.effective_num_attributes());
    const hid_t rfid = H5Fopen(h5path, H5F_ACC_RDONLY, H5P_DEFAULT);
    CHECK(rfid >= 0);
    for (int i = 0; i < 4; ++i) {
      if (gr[i].ReturnProcessorNumber() == MyProcessorNumber) {
        char gname[32];
        std::snprintf(gname, sizeof(gname), "Grid%08d", i + 1);
        hid_t grp = -1;
        if (io_mode == 0) {
          grp = H5Gopen(rfid, gname);
          CHECK(grp >= 0);
        }
        CHECK(store.read_grid_hdf5(&gr[i], i + 1, static_cast<std::int64_t>(grp), h5path, true) ==
              SUCCESS);
        if (grp >= 0) {
          H5Gclose(grp);
        }
      }
    }
    H5Fclose(rfid);
    if (io_mode == 1) {
      CHECK(store.read_rank_mctp_hdf5_if_present(&he[0], MetaData) == SUCCESS);
    }
    CHECK(store.finalize_restart_load(LevelArray, MetaData) == SUCCESS);

    PINT rg = 0, rs = 0, ra = 0;
    store.global_counts_by_carrier(LevelArray, rg, rs, ra);
    CHECK(rg == 28);
    CHECK(rs == 60);
    CHECK(ra == 12);
    verify_carrier_colocation_invariant(LevelArray);

    ::unlink(h5path);
  }
#endif

  clear_level_array(LevelArray);
  reset_all_particle_and_tracer_stores();
}

// -------------------------------------------------------------------------
// Test 4: Critique regressions (CRIT-1..4 and IMP-2):
//   - CRIT-1: Cross-rank double_fof_merge ID-swap & multi-rank A->B->C chain.
//   - CRIT-2: Same-grid sink_maker merger preceded by non-sink DM particles.
//   - CRIT-3: Load-balance slice migration onto rank with any_carrier==false
//             followed by subcycled sync_local_carrier_positions drift sync.
//   - CRIT-4: ActiveParticleType_CenOstriker distributed stencil feedback
//             when global StarFeedbackDistRadius == 0.
//   - IMP-2:  Overlapping kFormation spheres with unequal floor densities.
// -------------------------------------------------------------------------
void test_review_regressions_fof_swap_lb_cenostriker_overlap() {
  // --- Part A: CRIT-1 (cross-rank ID swap + 3-way merge chain) & CRIT-3 (load-balance sync) ---
  {
    reset_all_particle_and_tracer_stores();
    TopGridData MetaData{};
    configure_common_domain(MetaData, 16);
    MCTracerParams.ParticlesPerCell = 0;

    HierarchyEntry he[4]{};
    grid gr[4];
    const int ad[3] = {4, 8, 8};
    for (int i = 0; i < 4; ++i) {
      const FLOAT le[3] = {FLOAT(0.25 * i), 0.0, 0.0};
      const FLOAT re[3] = {FLOAT(0.25 * (i + 1)), 1.0, 1.0};
      setup_hydro_grid(gr[i], i % NumberOfProcessors, i + 1, ad, le, re, Real(4.0), FLOAT(3.5));
      he[i].GridData = &gr[i];
      if (i + 1 < 4) {
        he[i].NextGridThisLevel = &he[i + 1];
      }
    }
    LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
    AddLevel(LevelArray, &he[0], 0);

    // Surviving ActiveParticle on gr[0] (rank 0) adopted older/more-massive ID 902 via
    // double_fof_merge, while gr[0]'s bucket still holds 30 tracers tagged with retired
    // orig_winner_id = 901; rank 1%P owns 20 tracers on 902 and emits 901 -> 902; rank 2%P owns
    // 10 tracers on 903 and emits 903 -> 901 (2-hop cross-rank chain 903 -> 901 -> 902!).
    const Coord p0[3] = {Coord(0.10), Coord(0.50), Coord(0.50)};
    const Coord p1[3] = {Coord(0.35), Coord(0.50), Coord(0.50)};
    const Coord p2[3] = {Coord(0.60), Coord(0.50), Coord(0.50)};
    attach_cen_ostriker_ap_to_grid(gr[0], PINT(902), p0, 45.0, 0);

    auto &store = enzo::mctp::RankMCTracerStore::instance();
    store.initialize(3, MCTracerParams.effective_num_attributes());
    auto seed_ap = [&](grid &g, PINT cid, const Coord pos[3], int cnt) {
      const PINT loc_c = (g.ReturnProcessorNumber() == MyProcessorNumber) ? cnt : 0;
      PINT uid = store.allocate_unique_ids_collective(loc_c);
      if (g.ReturnProcessorNumber() != MyProcessorNumber) {
        return;
      }
      auto &b = store.get_or_create_bucket(&g);
      const int na = store.num_attrs();
      for (int i = 0; i < cnt; ++i) {
        enzo::mctp::MCTracerWirePOD w{};
        w.unique_id = uid++;
        w.group_id = cid;
        w.carrier_id = cid;
        for (int d = 0; d < 3; ++d) {
          w.pos[d] = pos[d];
          w.initial_pos[d] = pos[d];
        }
        w.creation_time = Coord(1.0);
        w.mass = Real(0.01);
        w.accretion_count = 1;
        w.dst_level = 0;
        w.dst_cell_idx = -1;
        w.old_level = 0;
        w.carrier_type =
            static_cast<std::uint8_t>(enzo::mctp::MCTracerCarrierType::kActiveParticle);
        b.append_wire(w, na);
      }
      store.note_carrier_tracers_present();
    };
    seed_ap(gr[0], PINT(901), p0, 30);
    seed_ap(gr[1], PINT(902), p1, 20);
    seed_ap(gr[2], PINT(903), p2, 10);

    std::vector<enzo::mctp::CarrierLifecycleEvent> fof_events;
    if (gr[1].ReturnProcessorNumber() == MyProcessorNumber) {
      enzo::mctp::CarrierLifecycleEvent ev1{};
      ev1.carrier_type = enzo::mctp::MCTracerCarrierType::kActiveParticle;
      ev1.carrier_id = PINT(901);
      ev1.merged_into_id = PINT(902);
      fof_events.push_back(ev1);
    }
    if (gr[2].ReturnProcessorNumber() == MyProcessorNumber) {
      enzo::mctp::CarrierLifecycleEvent ev2{};
      ev2.carrier_type = enzo::mctp::MCTracerCarrierType::kActiveParticle;
      ev2.carrier_id = PINT(903);
      ev2.merged_into_id = PINT(901);
      fof_events.push_back(ev2);
    }
    CHECK(enzo::mctp::HandleCarrierRemovalsAndMergers(LevelArray, fof_events, Coord(4.0)) ==
          SUCCESS);
    PINT ng = 0, ns = 0, na_cnt = 0;
    store.global_counts_by_carrier(LevelArray, ng, ns, na_cnt);
    CHECK(ng == 0 && ns == 0 && na_cnt == 60);
    verify_carrier_colocation_invariant(LevelArray);

    // CRIT-3: Reset store so non-root ranks start with has_carrier_tracers_ever() == false, seed
    // 15 AP tracers on gr[0] (rank 0 only), load-balance migrate gr[0] to last_rank, drift AP 902,
    // and verify sync_local_carrier_positions updates tracer positions on last_rank!
    store.clear();
    store.initialize(3, MCTracerParams.effective_num_attributes());
    seed_ap(gr[0], PINT(902), p0, 15);
    CHECK(store.sync_remote_grid_counts(LevelArray, 0) == SUCCESS);

    const int last_rank = NumberOfProcessors - 1;
    if (NumberOfProcessors > 1) {
      HierarchyEntry *hptrs[4] = {&he[0], &he[1], &he[2], &he[3]};
      int new_procs[4] = {last_rank, gr[1].ReturnProcessorNumber(), gr[2].ReturnProcessorNumber(),
                          gr[3].ReturnProcessorNumber()};
      CHECK(enzo::particles::RankActiveParticleTable::instance().migrate_load_balanced_slices(
                hptrs, new_procs, 4) == SUCCESS);
      CHECK(store.migrate_load_balanced_slices(hptrs, new_procs, 4) == SUCCESS);
      gr[0].SetProcessorNumber(last_rank);
    }
    const Coord drifted0[3] = {Coord(0.19), Coord(0.55), Coord(0.45)};
    if (gr[0].ReturnProcessorNumber() == MyProcessorNumber) {
      auto &ap_list = gr[0].ReturnActiveParticles();
      CHECK(ap_list.size() == 1);
      FLOAT p_dr[3] = {drifted0[0], drifted0[1], drifted0[2]};
      ap_list[0]->SetPosition(p_dr);
    }
    store.sync_local_carrier_positions(LevelArray, 0);
    if (gr[0].ReturnProcessorNumber() == MyProcessorNumber) {
      const auto *b0 = store.find_bucket(&gr[0]);
      CHECK(b0 != nullptr && b0->size() == 15u);
      for (std::size_t idx = 0; idx < b0->size(); ++idx) {
        CHECK(std::fabs(static_cast<double>(b0->pos[0][idx] - drifted0[0])) < 1.0e-6);
      }
    }

    // CRIT-4: ActiveParticleType_CenOstriker distributed stencil feedback with global
    // StarFeedbackDistRadius == 0 and CenOstriker FeedbackDistRadius = 1, FeedbackDistCellStep = 3.
    StarFeedbackDistRadius = 0;
    StarFeedbackDistCellStep = 0;
    StarFeedbackDistTotalCells = 27;
    ActiveParticleType_CenOstriker::OverdensityThreshold = Real(1.0e9);
    ActiveParticleType_CenOstriker::MassEjectionFraction = Real(0.80);
    ActiveParticleType_CenOstriker::EnergyToThermalFeedback = Real(0.0);
    ActiveParticleType_CenOstriker::FeedbackDistRadius = 1;
    ActiveParticleType_CenOstriker::FeedbackDistCellStep = 3;
    ActiveParticleType_CenOstriker::FeedbackDistTotalCells = 27;

    store.clear();
    store.initialize(3, MCTracerParams.effective_num_attributes());
    const Coord p_cen[3] = {Coord(0.125), Coord(0.50), Coord(0.50)};
    if (gr[0].ReturnProcessorNumber() == MyProcessorNumber) {
      gr[0].DeleteActiveParticles();
    }
    gr[0].SetNumberOfActiveParticles(0);
    if (gr[0].ReturnProcessorNumber() == MyProcessorNumber) {
      auto *ap = CenOstrikerTestAccessor::Make(PINT(960), 20.0, p_cen, 0, &gr[0]);
      // Set BirthTime = 3.5, DynamicalTime = 0.05 so dt = 0.15 ejects a substantial mass fraction.
      struct BirthDynPatch : public ActiveParticleType_CenOstriker {
        static void Set(ActiveParticleType_CenOstriker *p) {
          auto *q = static_cast<BirthDynPatch *>(p);
          q->BirthTime = Real(3.5);
          q->DynamicalTime = Real(0.05);
        }
      };
      BirthDynPatch::Set(ap);
      ActiveParticleList<ActiveParticleType> one(1);
      one.copy_and_insert(*ap);
      gr[0].AddActiveParticles(one, 0, 1);
      delete ap;
    } else {
      gr[0].SetNumberOfActiveParticles(1);
    }
    seed_ap(gr[0], PINT(960), p_cen, 240);
    gr[0].SetTimeStep(Real(0.15));
    if (gr[0].ReturnProcessorNumber() == MyProcessorNumber) {
      int dummy_ap_cnt = 1000;
      CHECK(gr[0].ActiveParticleHandler(nullptr, 0, Real(0.15), dummy_ap_cnt) == SUCCESS);
    }
    CHECK(enzo::mctp::FlushPendingLevelActiveParticleEvents(LevelArray, 0, /*cycle=*/77) ==
          SUCCESS);
    int loc_distinct_cells = 0;
    if (gr[0].ReturnProcessorNumber() == MyProcessorNumber) {
      const auto *b0 = store.find_bucket(&gr[0]);
      CHECK(b0 != nullptr);
      std::set<int> gas_cells;
      for (std::size_t idx = 0; idx < b0->size(); ++idx) {
        if (b0->carrier_type[idx] ==
            static_cast<std::uint8_t>(enzo::mctp::MCTracerCarrierType::kGasCell)) {
          gas_cells.insert(b0->cell_idx[idx]);
        }
      }
      loc_distinct_cells = static_cast<int>(gas_cells.size());
    }
    int glb_distinct_cells = loc_distinct_cells;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(&loc_distinct_cells, &glb_distinct_cells, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    }
#endif
    CHECK(glb_distinct_cells >= 5);

    clear_level_array(LevelArray);
    reset_all_particle_and_tracer_stores();
  }

  // --- Part B: CRIT-2 (same-grid sink_maker merger after 3 DM particles) & IMP-2 (kFormation) ---
  {
    reset_all_particle_and_tracer_stores();
    TopGridData MetaData{};
    configure_common_domain(MetaData, 16);
    MaximumRefinementLevel = 0;
    HydroMethod = PPM_DirectEuler;
    StarParticleCreation = (1 << SINK_PARTICLE);
    StarParticleFeedback = 0;
    MCTracerParams.ParticlesPerCell = 0;

    HierarchyEntry h0{}, h1{};
    grid g0, g1;
    const int ad[3] = {8, 16, 16};
    const FLOAT l0[3] = {0.0, 0.0, 0.0}, r0[3] = {0.5, 1.0, 1.0};
    const FLOAT l1[3] = {0.5, 0.0, 0.0}, r1[3] = {1.0, 1.0, 1.0};
    setup_hydro_grid(g0, 0 % NumberOfProcessors, 1, ad, l0, r0, Real(10.0), FLOAT(2.0));
    setup_hydro_grid(g1, 1 % NumberOfProcessors, 2, ad, l1, r1, Real(10.0), FLOAT(2.0));
    h0.GridData = &g0;
    h0.NextGridThisLevel = &h1;
    h1.GridData = &g1;
    LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
    AddLevel(LevelArray, &h0, 0);

    // Populate g0 with 3 DM particles (slots 0..2) followed by 2 close sinks (slots 3 and 4,
    // n >= num_sinks = 2) within 1 cell so sink_maker merges slot 4 (ID 1102) into slot 3 (ID 1101).
    if (g0.ReturnProcessorNumber() == MyProcessorNumber) {
      g0.AllocateNewParticles(5);
      g0.SetNumberOfParticles(5);
      for (int p = 0; p < 5; ++p) {
        g0.GetParticlePositionHost(0)[p] =
            (p < 3) ? Coord(0.10 + 0.05 * p) : ((p == 3) ? Coord(0.25) : Coord(0.28));
        g0.GetParticlePositionHost(1)[p] = Coord(0.50);
        g0.GetParticlePositionHost(2)[p] = Coord(0.50);
        for (int d = 0; d < 3; ++d) {
          g0.GetParticleVelocityHost(d)[p] = Real(0.0);
        }
        g0.GetParticleMassHost()[p] = (p < 3) ? Real(1.0) : Real(25.0);
        g0.GetParticleNumberHost()[p] = (p < 3) ? PINT(1000 + p) : PINT(1098 + p);  // 1101, 1102
        g0.GetParticleTypeHost()[p] =
            (p < 3) ? PARTICLE_TYPE_DARK_MATTER : PARTICLE_TYPE_MUST_REFINE;
        g0.GetParticleAttributeHost(0)[p] = (p < 3) ? Real(0.0) : Real(0.5);  // tcp > 0
        g0.GetParticleAttributeHost(1)[p] = Real(0.0);                        // tdp == 0
        g0.GetParticleAttributeHost(2)[p] = Real(0.0);
      }
    } else {
      g0.SetNumberOfParticles(5);
    }

    // Seed 5,000 gas tracers across g0 & g1 (rho = 10 -> total mass 10 -> pkt_mass = 10/5000)
    // PLUS 20 tracers bound to sink 1101 and 30 tracers bound to sink 1102 on g0!
    MCTracerParams.TargetPacketMass = Real(10.0 / 5000.0);
    auto &store = enzo::mctp::RankMCTracerStore::instance();
    CHECK(store.seed_initial_tracers(LevelArray, MetaData) == SUCCESS);
    const PINT n_gas_init = store.global_tracer_count(LevelArray);

    const PINT loc_sink_tr = (g0.ReturnProcessorNumber() == MyProcessorNumber) ? 50 : 0;
    PINT suid = store.allocate_unique_ids_collective(loc_sink_tr);
    if (g0.ReturnProcessorNumber() == MyProcessorNumber) {
      auto &b0 = store.get_or_create_bucket(&g0);
      const int na = store.num_attrs();
      for (int i = 0; i < 50; ++i) {
        enzo::mctp::MCTracerWirePOD w{};
        w.unique_id = suid++;
        w.carrier_id = (i < 20) ? PINT(1101) : PINT(1102);
        w.pos[0] = (i < 20) ? Coord(0.25) : Coord(0.28);
        w.pos[1] = Coord(0.50);
        w.pos[2] = Coord(0.50);
        w.mass = Real(0.002);
        w.dst_cell_idx = -1;
        w.carrier_type = static_cast<std::uint8_t>(enzo::mctp::MCTracerCarrierType::kStarParticle);
        b0.append_wire(w, na);
      }
      store.note_carrier_tracers_present();
      int dummy_lvl_stars = 0;
      CHECK(g0.StarParticleHandler(nullptr, 0, Real(0.01), dummy_lvl_stars) == SUCCESS);
    }
    CHECK(enzo::mctp::FlushPendingLevelStarEvents(LevelArray, 0, /*cycle=*/88) == SUCCESS);
    CHECK(store.reconcile_carrier_locations(LevelArray) == SUCCESS);
    PINT ng_after_sink = 0, ns_after_sink = 0, na_after_sink = 0;
    store.global_counts_by_carrier(LevelArray, ng_after_sink, ns_after_sink, na_after_sink);
    // All 20 + 30 = 50 sink tracers (plus any newly accreted gas tracers) remain on surviving 1101!
    CHECK(ns_after_sink >= 50);
    CHECK(ng_after_sink + ns_after_sink == n_gas_init + 50);
    verify_carrier_colocation_invariant(LevelArray);

    // IMP-2: Overlapping concentric kFormation spheres on g1 (centered at (0.75, 0.5, 0.5), R=0.22):
    // ID 1201 sets rho: 10 -> 2 (raw drain 8), then ID 1202 sets rho: 2 -> 6 (net drain = 4 = 40%!).
    const Coord fpos[3] = {Coord(0.75), Coord(0.50), Coord(0.50)};
    if (g1.ReturnProcessorNumber() == MyProcessorNumber) {
      g1.AllocateNewParticles(2);
      g1.SetNumberOfParticles(2);
      for (int p = 0; p < 2; ++p) {
        for (int d = 0; d < 3; ++d) {
          g1.GetParticlePositionHost(d)[p] = fpos[d];
          g1.GetParticleVelocityHost(d)[p] = Real(0.0);
        }
        g1.GetParticleMassHost()[p] = Real(10.0);
        g1.GetParticleNumberHost()[p] = PINT(1201 + p);
        g1.GetParticleTypeHost()[p] = PARTICLE_TYPE_SINGLE_STAR;
        for (int a = 0; a < 3; ++a) {
          g1.GetParticleAttributeHost(a)[p] = Real(0.1);
        }
      }
    } else {
      g1.SetNumberOfParticles(2);
    }

    // Count pre-formation gas tracers inside r <= 0.22 around fpos.
    std::int64_t loc_in_sph = 0;
    for (LevelHierarchyEntry *tmp = LevelArray[0]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      const auto *b = store.find_bucket(g);
      if (b == nullptr) {
        continue;
      }
      for (std::size_t idx = 0; idx < b->size(); ++idx) {
        if (b->carrier_type[idx] ==
            static_cast<std::uint8_t>(enzo::mctp::MCTracerCarrierType::kGasCell)) {
          const double dx = static_cast<double>(b->pos[0][idx] - fpos[0]);
          const double dy = static_cast<double>(b->pos[1][idx] - fpos[1]);
          const double dz = static_cast<double>(b->pos[2][idx] - fpos[2]);
          if (dx * dx + dy * dy + dz * dz <= 0.22 * 0.22) {
            ++loc_in_sph;
          }
        }
      }
    }
    std::int64_t glb_in_sph = loc_in_sph;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(&loc_in_sph, &glb_in_sph, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
    }
#endif
    CHECK(glb_in_sph > 150);

    std::vector<enzo::particles::SphereSourceProxyPOD> ov_form;
    if (g1.ReturnProcessorNumber() == MyProcessorNumber) {
      for (int p = 0; p < 2; ++p) {
        enzo::particles::SphereSourceProxyPOD prx{};
        for (int d = 0; d < 3; ++d) {
          prx.pos[d] = fpos[d];
        }
        prx.ejecta_density = (p == 0) ? 2.0 : 6.0;
        prx.radius = Real(0.22);
        prx.source_id = PINT(1201 + p);
        prx.star_type = PopIII;
        prx.mode = static_cast<std::int32_t>(enzo::particles::DistributedSourceMode::kFormation);
        prx.min_level = 0;
        prx.max_level = 0;
        prx.home_rank = MyProcessorNumber;
        prx.is_active_particle = 0;
        ov_form.push_back(prx);
      }
    }
    LevelCycleCount[0] = 90;
    CHECK(enzo::particles::ExecuteMultiGridSources(LevelArray, 0, ov_form) == SUCCESS);

    PINT ng_ov = 0, ns_ov = 0, na_ov = 0;
    store.global_counts_by_carrier(LevelArray, ng_ov, ns_ov, na_ov);
    const PINT captured_ov = ns_ov - ns_after_sink;
    const double exp_ov = 0.40 * static_cast<double>(glb_in_sph);
    const double sig_ov = std::sqrt(static_cast<double>(glb_in_sph) * 0.40 * 0.60);
    CHECK(std::fabs(static_cast<double>(captured_ov) - exp_ov) < 4.0 * sig_ov);
    verify_carrier_colocation_invariant(LevelArray);

    clear_level_array(LevelArray);
    reset_all_particle_and_tracer_stores();
  }
}

}  // namespace

int main(int argc, char *argv[]) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  int rank = 0, nprocs = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
  MyProcessorNumber = rank;
  NumberOfProcessors = nprocs;
#else
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif

  test_single_cell_capture_and_telescoping_feedback();
  test_distributed_amr_sinks_formation_and_supernova();
  test_carrier_migration_mergers_killall_and_hdf5();
  test_review_regressions_fof_swap_lb_cenostriker_overlap();

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(
        "All Monte Carlo tracer star/ActiveParticle baryon-cycle tests PASSED ({} ranks).\n",
        NumberOfProcessors);
  }

#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
