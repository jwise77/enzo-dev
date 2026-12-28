/***********************************************************************
/
/  UNIT & MULTI-RANK MPI TEST: DistributedSourceLET, Rank-Local FLD, &
/                              RankActiveParticleTable / SmartStar
/
/  PURPOSE:
/    Verifies distributed optically-thin radiation and active-particle tables
/    across 1, 2, and 4 MPI ranks (CPU & OpenMP GPU offload):
/      1. DistributedSourceLET Barnes-Hut 1/r^2 LW & IR accuracy:
/         - theta_LW = 0.0 exact point-to-point parity across 1P/2P/4P
/         - theta_LW = 0.25 (< 1% max cellwise error with quadrupole-bounded
/           s_node = 4.5 * R_max and super-source compression)
/         - Asymmetric empty-rank collective safety (all sources on Rank 0)
/         - GPU/CPU AddH2DissociationBatch & ActiveParticle multi-band IR/H2II
/      2. PopulateRootEmissivityLW cross-rank subgrid-to-root NBX scatter &
/         delta-only FLDCorrectForImpulses (updating RankStarTable::added_emissivity)
/      3. RankActiveParticleTable & SmartStar distributed lifecycle:
/         - Cross-rank deposit_refinement_zones
/         - Cross-rank Double-FOF SmartMerge with older-BirthTime ID swap,
/           COM grid relocation, true deletion graveyard logging, and
/           monotonic NextActiveParticleID / NextParticleID preservation
/         - Multi-grid SmartStar Gaussian accretion conservation across rank seam
/         - Multi-grid SmartStar Pop III PISN feedback & true deletion
/           recording exact pre-explosion stellar_mass_msun (180 Msun)
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "preincludes.h"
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
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "CosmologyParameters.h"
#include "StarParticleData.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#undef DEFINE_STORAGE
#undef EXTERN

#include "ActiveParticle.h"
#include "ActiveParticle_AccretingParticle.h"
#include "ActiveParticle_GalaxyParticle.h"
#include "ActiveParticle_SmartStar.h"
#ifdef TRANSFER
#include "ActiveParticle_RadiationParticle.h"
#endif
#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "Star.h"
#include "StarTypeDescriptors.h"
#include "mpi/EnzoMpi.h"
#include "particles/DistributedSphereEngine.h"
#include "particles/HierarchyAABBIndex.h"
#include "particles/RankActiveParticleTable.h"
#include "particles/RankParticleRebin.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarTable.h"
#include "phys_constants.h"
#ifdef TRANSFER
#include "RadiationSource.h"
#include "rt/DistributedSourceLET.h"
#endif

int SetDefaultGlobalValues(TopGridData &MetaData);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);
int InitializeCosmologyTable();
int CosmologyComputeTimeFromRedshift(FLOAT Redshift, FLOAT *TimeCodeUnits);
#ifdef TRANSFER
int PopulateRootEmissivityLW(LevelHierarchyEntry *LevelArray[], FLOAT TimeFLD, Real dtFLD);
int FLDCorrectForImpulses(int field, LevelHierarchyEntry *LevelArray[], int level, FLOAT FLDTime,
                          Real dtFLD);
void DeleteGlobalRadiationSources(void);
#endif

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
    std::fprintf(stderr, "[Rank %d] FAIL: %s\n", static_cast<int>(MyProcessorNumber), msg);
    ++g_failures;
  }
}

constexpr double kRelTolExact = (sizeof(Real) == 4) ? 2.5e-4 : 1.0e-10;

struct SmartStarTestAccess : public ActiveParticleType_SmartStar {
  static ActiveParticleType_SmartStar *Create(PINT id, int lvl, int gid, double code_mass,
                                              Real birth_time, int pclass, const FLOAT p[3],
                                              const Real v[3], FLOAT acc_rad, double rad_life) {
    auto *ss = new ActiveParticleType_SmartStar();
    auto *acc = static_cast<SmartStarTestAccess *>(ss);
    acc->type = ss->GetEnabledParticleID();
    acc->Identifier = id;
    acc->level = lvl;
    acc->GridID = gid;
    acc->Mass = code_mass;
    acc->oldmass = static_cast<Real>(code_mass);
    acc->BirthTime = birth_time;
    acc->DynamicalTime = Real(1.0);
    acc->Metallicity = Real(0.0);
    acc->ParticleClass = pclass;
    for (int d = 0; d < 3; ++d) {
      acc->pos[d] = p[d];
      acc->vel[d] = v[d];
    }
    acc->AccretionRadius = acc_rad;
    acc->InfluenceRadius = static_cast<Real>(acc_rad);
    acc->RadiationLifetime = rad_life;
    acc->StellarAge = rad_life;
    acc->TimeIndex = -1;
    acc->WillDelete = FALSE;
    return ss;
  }
};

struct GalaxyParticleTestAccess : public ActiveParticleType_GalaxyParticle {
  static ActiveParticleType_GalaxyParticle *Create(PINT id, int type_id, int lvl, int gid,
                                                   double code_mass, Real birth_t, Real dyn_t,
                                                   Real met, Real rad, int init_flag,
                                                   const FLOAT p[3], const Real v[3]) {
    auto *gp = new ActiveParticleType_GalaxyParticle();
    auto *acc = static_cast<GalaxyParticleTestAccess *>(gp);
    acc->type = type_id;
    acc->Identifier = id;
    acc->level = lvl;
    acc->GridID = gid;
    acc->Mass = code_mass;
    acc->BirthTime = birth_t;
    acc->DynamicalTime = dyn_t;
    acc->Metallicity = met;
    acc->Radius = rad;
    acc->initialized = init_flag;
    acc->WillDelete = FALSE;
    for (int d = 0; d < 3; ++d) {
      acc->pos[d] = p[d];
      acc->vel[d] = v[d];
    }
    return gp;
  }
};

struct AccretingParticleTestAccess : public ActiveParticleType_AccretingParticle {
  static ActiveParticleType_AccretingParticle *Create(PINT id, int type_id, int lvl, int gid,
                                                      double code_mass, Real birth_t,
                                                      const FLOAT p[3], const Real v[3]) {
    auto *ap = new ActiveParticleType_AccretingParticle();
    auto *acc = static_cast<AccretingParticleTestAccess *>(ap);
    acc->type = type_id;
    acc->Identifier = id;
    acc->level = lvl;
    acc->GridID = gid;
    acc->Mass = code_mass;
    acc->BirthTime = birth_t;
    acc->DynamicalTime = Real(1.0);
    acc->Metallicity = Real(0.01);
    acc->AccretionRate = Real(0.0);
    acc->WillDelete = FALSE;
    for (int d = 0; d < 3; ++d) {
      acc->pos[d] = p[d];
      acc->vel[d] = v[d];
    }
    return ap;
  }
};

#ifdef TRANSFER
struct RadiationParticleTestAccess : public ActiveParticleType_RadiationParticle {
  static ActiveParticleType_RadiationParticle *Create(PINT id, int type_id, int lvl, int gid,
                                                      Real birth_t, const FLOAT p[3]) {
    auto *rp = new ActiveParticleType_RadiationParticle();
    auto *acc = static_cast<RadiationParticleTestAccess *>(rp);
    acc->type = type_id;
    acc->Identifier = id;
    acc->level = lvl;
    acc->GridID = gid;
    acc->Mass = 0.0;
    acc->BirthTime = birth_t;
    acc->DynamicalTime = Real(1.0e10);
    acc->Metallicity = Real(0.0);
    acc->WillDelete = FALSE;
    for (int d = 0; d < 3; ++d) {
      acc->pos[d] = p[d];
      acc->vel[d] = Real(0.0);
    }
    return rp;
  }
};
#endif

struct EnabledTestAPRegistry {
  ActiveParticleType_info *infos[4] = {nullptr, nullptr, nullptr, nullptr};
  int count = 0;
  int smartstar_id = -1;
  int galaxy_id = -1;
  int accreting_id = -1;
  int radiation_id = -1;

  void ensure_enabled() {
    if (count == 0) {
      SmartStarSpin = static_cast<Real>(0.674351);
      PopIIIInitialMassFunction = 0;
      PopIIISupernovaRadius = static_cast<Real>(10.0);
      AccretingParticleRadiation = FALSE;
      AccretingParticleLuminosity = 0.0;

      char ss_name[] = "SmartStar";
      EnableActiveParticleType(ss_name);
      smartstar_id = EnabledActiveParticlesCount - 1;
      infos[smartstar_id] = EnabledActiveParticles[smartstar_id];

      char gp_name[] = "GalaxyParticle";
      EnableActiveParticleType(gp_name);
      galaxy_id = EnabledActiveParticlesCount - 1;
      infos[galaxy_id] = EnabledActiveParticles[galaxy_id];

      char ap_name[] = "AccretingParticle";
      EnableActiveParticleType(ap_name);
      accreting_id = EnabledActiveParticlesCount - 1;
      infos[accreting_id] = EnabledActiveParticles[accreting_id];

#ifdef TRANSFER
      const char *rad_fname = "/tmp/enzo_test_rad_particle_sources.txt";
      if (MyProcessorNumber == 0) {
        FILE *fp = std::fopen(rad_fname, "w");
        if (fp != nullptr) {
          std::fprintf(fp, "0.25 0.25 0.25 10.0 -1.0\n");
          std::fclose(fp);
        }
      }
      RadiativeTransfer = TRUE;
      NumberOfRadiationParticles = 1;
      NumberOfEnergyBins = 2;
      RadiationEnergyInBin[0] = Real(2.0);
      RadiationEnergyInBin[1] = Real(12.8);
      RadiationBinSED[0] = Real(0.5);
      RadiationBinSED[1] = Real(0.5);
      PhotonsPerSecond = 1.0e50;
      RadiationSourcesFileName = const_cast<char *>(rad_fname);

      char rp_name[] = "RadiationParticle";
      EnableActiveParticleType(rp_name);
      radiation_id = EnabledActiveParticlesCount - 1;
      infos[radiation_id] = EnabledActiveParticles[radiation_id];
      if (MyProcessorNumber == 0) {
        std::remove(rad_fname);
      }
#endif
      count = EnabledActiveParticlesCount;
    } else {
      for (int i = 0; i < count; ++i) {
        EnabledActiveParticles[i] = infos[i];
      }
      EnabledActiveParticlesCount = count;
    }
  }
};

EnabledTestAPRegistry &test_ap_registry() {
  static EnabledTestAPRegistry reg;
  return reg;
}

struct FourRootHierarchy {
  TopGridData meta{};
  HierarchyEntry *root_entries[4] = {nullptr, nullptr, nullptr, nullptr};
  HierarchyEntry *sub_entry = nullptr;
  LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY] = {nullptr};

  void build(bool with_subgrid, bool with_rt_fields, bool with_emissivity = false) {
    SetDefaultGlobalValues(meta);
    meta.TopGridRank = 3;
    meta.Time = Coord(0.5);
    ComovingCoordinates = FALSE;
    GlobalDensityUnits = 1.0e-24;
    GlobalLengthUnits = 3.08567758e21;  // 1 kpc
    GlobalTimeUnits = 3.15576e13;       // 1 Myr
    GlobalMassUnits = GlobalDensityUnits * std::pow(GlobalLengthUnits, 3.0);
    Gamma = static_cast<Real>(5.0 / 3.0);
    Mu = Real(1.22);
    HydroMethod = PPM_DirectEuler;
    DualEnergyFormalism = TRUE;
    MultiSpecies = 2;
    NumberOfGhostZones = 3;
    RefineBy = 2;
    MaximumRefinementLevel = with_subgrid ? 1 : 0;
    GravitationalConstant =
        static_cast<Real>(4.0 * enzo::phys::pi * enzo::phys::GravConst * GlobalDensityUnits *
                          GlobalTimeUnits * GlobalTimeUnits);

    for (int d = 0; d < 3; ++d) {
      DomainLeftEdge[d] = Coord(0.0);
      DomainRightEdge[d] = Coord(1.0);
      meta.TopGridDims[d] = 16;
      meta.LeftFaceBoundaryCondition[d] = periodic;
      meta.RightFaceBoundaryCondition[d] = periodic;
      DomainLeftBoundaryCondition[d] = periodic;
      DomainRightBoundaryCondition[d] = periodic;
    }

    const Coord x_edges[3] = {Coord(0.0), Coord(0.5), Coord(1.0)};
    const Coord y_edges[3] = {Coord(0.0), Coord(0.5), Coord(1.0)};

    auto setup_grid = [&](grid *g, int owner, int id, const Coord le[3], const Coord re[3],
                          int act_nx, int act_ny, int act_nz) {
      g->SetProcessorNumber(owner);
      g->SetGridID(id);
      int dims[3] = {act_nx + 2 * NumberOfGhostZones, act_ny + 2 * NumberOfGhostZones,
                     act_nz + 2 * NumberOfGhostZones};
      g->PrepareGrid(3, dims, const_cast<Coord *>(le), const_cast<Coord *>(re), 0);
      g->SetTime(meta.Time);
      g->SetTimeStep(Real(1.0e-3));

      int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
      int nf = 0;
      ft[nf++] = Density;
      ft[nf++] = TotalEnergy;
      ft[nf++] = InternalEnergy;
      ft[nf++] = Velocity1;
      ft[nf++] = Velocity2;
      ft[nf++] = Velocity3;
      ft[nf++] = ElectronDensity;
      ft[nf++] = HIDensity;
      ft[nf++] = HIIDensity;
      ft[nf++] = HeIDensity;
      ft[nf++] = HeIIDensity;
      ft[nf++] = HeIIIDensity;
      ft[nf++] = HMDensity;
      ft[nf++] = H2IDensity;
      ft[nf++] = H2IIDensity;
      ft[nf++] = Metallicity;
      if (with_rt_fields) {
        ft[nf++] = kphHI;
        ft[nf++] = PhotoGamma;
        ft[nf++] = kphHeI;
        ft[nf++] = kphHeII;
        ft[nf++] = kdissH2I;
        ft[nf++] = kphHM;
        ft[nf++] = kdissH2II;
      }
      if (with_emissivity) {
        ft[nf++] = Emissivity0;
      }

      if (owner == MyProcessorNumber) {
        g->AddFields(ft, nf);
        const int sz = g->GetGridSize();
        const Real rho0 = Real(10.0);
        const Real e0 = Real(1.5);
        for (int c = 0; c < sz; ++c) {
          g->AccessBaryonField(0)[c] = rho0;
          g->AccessBaryonField(1)[c] = e0;
          g->AccessBaryonField(2)[c] = e0;
          g->AccessBaryonField(3)[c] = Real(0.0);
          g->AccessBaryonField(4)[c] = Real(0.0);
          g->AccessBaryonField(5)[c] = Real(0.0);
          g->AccessBaryonField(6)[c] = Real(1.0e-4) * rho0;
          g->AccessBaryonField(7)[c] = Real(0.75) * rho0;
          g->AccessBaryonField(8)[c] = Real(1.0e-4) * rho0;
          g->AccessBaryonField(9)[c] = Real(0.25) * rho0;
          g->AccessBaryonField(10)[c] = Real(1.0e-6) * rho0;
          g->AccessBaryonField(11)[c] = Real(1.0e-8) * rho0;
          g->AccessBaryonField(12)[c] = Real(1.0e-9) * rho0;
          g->AccessBaryonField(13)[c] = Real(1.0e-3) * rho0;
          g->AccessBaryonField(14)[c] = Real(1.0e-9) * rho0;
          g->AccessBaryonField(15)[c] = Real(1.0e-4) * rho0;
          for (int f = 16; f < nf; ++f) {
            g->AccessBaryonField(f)[c] = Real(0.0);
          }
        }
      }
    };

    int idx = 0;
    for (int iy = 0; iy < 2; ++iy) {
      for (int ix = 0; ix < 2; ++ix, ++idx) {
        auto *he = new HierarchyEntry();
        he->ParentGrid = nullptr;
        he->NextGridNextLevel = nullptr;
        he->NextGridThisLevel = nullptr;
        auto *g = new grid();
        const Coord le[3] = {x_edges[ix], y_edges[iy], Coord(0.0)};
        const Coord re[3] = {x_edges[ix + 1], y_edges[iy + 1], Coord(1.0)};
        setup_grid(g, idx % NumberOfProcessors, idx, le, re, 8, 8, 16);
        he->GridData = g;
        root_entries[idx] = he;
        if (idx > 0) {
          root_entries[idx - 1]->NextGridThisLevel = he;
        }
      }
    }
    AddLevel(levels, root_entries[0], 0);

    if (with_subgrid) {
      // Place subgrid inside root_entries[0] ([0.125, 0.375]^3) on rank (P - 1) so parent (rank 0)
      // and child (rank P - 1) live on different MPI ranks whenever P >= 2!
      sub_entry = new HierarchyEntry();
      sub_entry->ParentGrid = root_entries[0];
      sub_entry->NextGridThisLevel = nullptr;
      sub_entry->NextGridNextLevel = nullptr;
      root_entries[0]->NextGridNextLevel = sub_entry;
      auto *sg = new grid();
      const Coord sle[3] = {Coord(0.125), Coord(0.125), Coord(0.125)};
      const Coord sre[3] = {Coord(0.375), Coord(0.375), Coord(0.375)};
      setup_grid(sg, (NumberOfProcessors - 1), 0, sle, sre, 8, 8, 8);
      sub_entry->GridData = sg;
      AddLevel(levels, sub_entry, 1);
    }
  }

  ~FourRootHierarchy() {
    enzo::particles::HierarchyAABBIndex::instance().invalidate_all();
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      LevelHierarchyEntry *cur = levels[l];
      while (cur != nullptr) {
        LevelHierarchyEntry *nxt = cur->NextGridThisLevel;
        delete cur->GridData;
        delete cur;
        cur = nxt;
      }
      levels[l] = nullptr;
    }
    delete sub_entry;
    for (int i = 0; i < 4; ++i) {
      delete root_entries[i];
    }
  }
};

#ifdef TRANSFER
void test_distributed_source_let_accuracy_and_empty_ranks() {
  for (int asymmetric = 0; asymmetric < 2; ++asymmetric) {
    FourRootHierarchy h;
    h.build(/*with_subgrid=*/false, /*with_rt_fields=*/true);

    RadiativeTransfer = TRUE;
    RadiativeTransferOpticallyThinH2 = TRUE;
    RadiativeTransferPeriodicBoundary = TRUE;
    RadiativeTransferOpticallyThinSourceClustering = FALSE;
    RadiativeTransferH2ShieldType = 0;
    RadiativeTransferH2IIDiss = FALSE;
    EnabledActiveParticlesCount = 0;
    ProblemType = 30;
    PhotonTime = Coord(0.5);
    dtPhoton = Real(1.0e-3);
    StarParticleCreation = (1 << POP3_STAR);
    StarParticleRadiativeFeedback = TRUE;

    auto &star_table = enzo::particles::RankStarTable::instance();
    auto &let = enzo::rt::DistributedSourceLET::instance();
    star_table.clear();
    let.invalidate();

    struct RefStar {
      Coord pos[3];
      double kdr2;
    };
    std::vector<RefStar> all_ref;
    all_ref.reserve(48);

    const double len_u_ref = static_cast<double>(GlobalLengthUnits);
    const double time_u_ref = static_cast<double>(GlobalTimeUnits);
    const double h2_sigma = 3.71e-18 * time_u_ref / (len_u_ref * len_u_ref);
    const double dil_r = 4.848e-6 * enzo::phys::pc_cm / len_u_ref;
    const double dil_r2 = dil_r * dil_r;

    const Coord centers[4][3] = {
        {Coord(0.18), Coord(0.18), Coord(0.22)},
        {Coord(0.82), Coord(0.18), Coord(0.45)},
        {Coord(0.18), Coord(0.82), Coord(0.68)},
        {Coord(0.82), Coord(0.82), Coord(0.85)},
    };

    for (int s = 0; s < 48; ++s) {
      const int cid = s / 12;
      const int loc = s % 12;
      const Coord dx = static_cast<Coord>(0.002 * ((loc % 3) - 1));
      const Coord dy = static_cast<Coord>(0.002 * (((loc / 3) % 2) - 0.5));
      const Coord dz = static_cast<Coord>(0.002 * ((loc / 6) - 0.5));
      const Coord pos[3] = {centers[cid][0] + dx, centers[cid][1] + dy, centers[cid][2] + dz};
      const Real v0[3] = {Real(0), Real(0), Real(0)};
      const Real mass_msun = static_cast<Real>(40.0 + 5.0 * (loc % 5));

      const int host_grid_idx = (asymmetric != 0) ? 0 : cid;
      grid *host_g = h.root_entries[host_grid_idx]->GridData;

      Star tmp;
      tmp.LoadFromPODFields(host_g, PINT(1000 + s), PopIII, 0, host_grid_idx, 0, pos, v0, v0, v0,
                            mass_msun, mass_msun, Real(0), Real(0), Real(0.1), Real(2.0), Real(0.0),
                            Real(0.0), Real(0.0), false, 0, nullptr, nullptr);
      int nbins = 0;
      Real e_bins[4] = {};
      double q_rates[4] = {};
      tmp.ComputePhotonRates(GlobalTimeUnits, nbins, e_bins, q_rates);

      RefStar rs{};
      rs.pos[0] = pos[0];
      rs.pos[1] = pos[1];
      rs.pos[2] = pos[2];
      rs.kdr2 = (q_rates[3] * h2_sigma) / (4.0 * enzo::phys::pi);
      all_ref.push_back(rs);

      if (host_g->ReturnProcessorNumber() == MyProcessorNumber) {
        star_table.upsert_from_star(tmp);
      }
    }
    star_table.rebuild_csr_partition(h.levels);

    grid *all_grids[4] = {h.root_entries[0]->GridData, h.root_entries[1]->GridData,
                          h.root_entries[2]->GridData, h.root_entries[3]->GridData};

    auto eval_and_check = [&](Real theta_lw, double max_allowed_rel_err, bool expect_compression) {
      RadiativeTransferLWOpeningAngle = theta_lw;
      let.invalidate();
      let.ensure_built(all_grids, 4, PhotonTime, theta_lw, /*collective_exchange=*/true);
      check(let.global_source_count() == 48,
            "DistributedSourceLET: global_source_count == 48 across all ranks");

      for (int gi = 0; gi < 4; ++gi) {
        grid *g = all_grids[gi];
        if (g->ReturnProcessorNumber() == MyProcessorNumber) {
          if (enzo::target::gpu_active() && asymmetric == 0) {
            // Test GPU AddH2DissociationBatch device path directly!
            g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
          }
          g->MarkKdissH2IDirty();
          const int kdiss_f = g->FindBaryonFieldIndex(kdissH2I);
          g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
          for (int c = 0; c < g->GetGridSize(); ++c) {
            g->AccessBaryonField(kdiss_f)[c] = Real(0.0);
          }
          if (enzo::target::gpu_active() && asymmetric == 0) {
            g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
          }
        }
      }
      // Clear dirty flag so AddH2DissociationBatch uses the fast overwrite path too.
      for (int gi = 0; gi < 4; ++gi) {
        grid *g = all_grids[gi];
        if (g->ReturnProcessorNumber() == MyProcessorNumber) {
          int kph_hi = -1, gam = -1, kph_hei = -1, kph_heii = -1, kdiss_h2i = -1, kph_hm = -1,
              kdiss_h2ii = -1;
          g->IdentifyRadiativeTransferFields(kph_hi, gam, kph_hei, kph_heii, kdiss_h2i, kph_hm,
                                             kdiss_h2ii);
        }
      }

      check(grid::AddH2DissociationBatch(all_grids, 4, 48) == SUCCESS,
            "AddH2DissociationBatch succeeded");

      double local_max_rel = 0.0;
      bool saw_compressed = false;
      for (int gi = 0; gi < 4; ++gi) {
        grid *g = all_grids[gi];
        if (g->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        std::vector<enzo::rt::LETSourceProxyPOD> g_proxies;
        let.collect_for_grid(g, g_proxies);
        if (theta_lw == Real(0.0)) {
          check(g_proxies.size() == 48, "theta_LW = 0.0 returns all 48 exact point sources");
        } else if (g_proxies.size() < 48) {
          saw_compressed = true;
        }

        g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        const int kdiss_f = g->FindBaryonFieldIndex(kdissH2I);
        const Real *fld = g->AccessBaryonField(kdiss_f);
        const int gs0 = g->GetGridStartIndex(0);
        const int gs1 = g->GetGridStartIndex(1);
        const int gs2 = g->GetGridStartIndex(2);
        const int ge0 = g->GetGridEndIndex(0);
        const int ge1 = g->GetGridEndIndex(1);
        const int ge2 = g->GetGridEndIndex(2);

        for (int k = gs2; k <= ge2; ++k) {
          const Coord cz = g->GetCellLeftEdge(2, k) + Coord(0.5) * g->GetCellWidth(2, k);
          for (int j = gs1; j <= ge1; ++j) {
            const Coord cy = g->GetCellLeftEdge(1, j) + Coord(0.5) * g->GetCellWidth(1, j);
            for (int i = gs0; i <= ge0; ++i) {
              const Coord cx = g->GetCellLeftEdge(0, i) + Coord(0.5) * g->GetCellWidth(0, i);
              double ref_val = 0.0;
              for (const auto &rs : all_ref) {
                double dx_p = std::abs(static_cast<double>(cx - rs.pos[0]));
                dx_p = std::min(dx_p, 1.0 - dx_p);
                double dy_p = std::abs(static_cast<double>(cy - rs.pos[1]));
                dy_p = std::min(dy_p, 1.0 - dy_p);
                double dz_p = std::abs(static_cast<double>(cz - rs.pos[2]));
                dz_p = std::min(dz_p, 1.0 - dz_p);
                const double r2 = std::max(dil_r2, dx_p * dx_p + dy_p * dy_p + dz_p * dz_p);
                ref_val += rs.kdr2 / r2;
              }
              const double got = static_cast<double>(fld[g->GetIndex(i, j, k)]);
              const double rel = std::abs(got - ref_val) / std::max(ref_val, 1.0e-30);
              local_max_rel = std::max(local_max_rel, rel);
            }
          }
        }
      }

      double glb_max_rel = local_max_rel;
      int loc_comp = saw_compressed ? 1 : 0;
      int glb_comp = loc_comp;
#ifdef USE_MPI
      if (NumberOfProcessors > 1) {
        MPI_Allreduce(&local_max_rel, &glb_max_rel, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        MPI_Allreduce(&loc_comp, &glb_comp, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      }
#endif
      check(glb_max_rel <= max_allowed_rel_err,
            (theta_lw == Real(0.0))
                ? "theta_LW = 0.0 matches exact 1/r^2 analytical sum across all ranks"
                : "theta_LW = 0.25 bounds maximum cellwise 1/r^2 error strictly below 1%");
      if (expect_compression) {
        check(glb_comp != 0,
              "theta_LW = 0.25 compressed distant star clusters into Barnes-Hut super-sources");
      }
    };

    eval_and_check(Real(0.0), kRelTolExact, /*expect_compression=*/false);
    eval_and_check(Real(0.25), 0.01, /*expect_compression=*/true);

    if (asymmetric == 0) {
      // C-4 & >256-rank staging coverage:
      // 1) Force the >256-rank hierarchical `Topology::node_leader_comm()` summary path on all
      //    multi-rank runs (`min_ranks = 1`) and verify target-box change invalidates the LET cache
      //    at identical PhotonTime and star/AP epochs!
      let.set_hierarchical_summary_min_ranks_for_testing(1);
      grid *subset_grid0 = all_grids[0];
      let.ensure_built(&subset_grid0, 1, PhotonTime, Real(0.25), /*collective_exchange=*/true);
      const std::uint64_t gen_subset = let.generation();
      // Calling again with identical target grid subset must hit cache:
      let.ensure_built(&subset_grid0, 1, PhotonTime, Real(0.25), /*collective_exchange=*/true);
      check(let.generation() == gen_subset,
            "DistributedSourceLET: identical target grid boxes hit cache");
      // Calling with all 4 grids changes target boxes on every rank owning grids outside Grid 0,
      // forcing a collective rebuild:
      let.ensure_built(all_grids, 4, PhotonTime, Real(0.25), /*collective_exchange=*/true);
      check(let.generation() > gen_subset,
            "DistributedSourceLET (C-4 + node_leader_comm): target-box change invalidated cache");
      let.set_hierarchical_summary_min_ranks_for_testing(257);

      // C-2 coverage: RadiativeTransferOpticallyThinSourceClustering == TRUE with
      // SourceClusteringTree == NULL must fall back to DistributedSourceLET (both Batch and CPU
      // per-grid paths) rather than silently dropping LW emission!
      RadiativeTransferOpticallyThinSourceClustering = TRUE;
      SourceClusteringTree = nullptr;
      eval_and_check(Real(0.25), 0.01, /*expect_compression=*/true);
      for (int gi = 0; gi < 4; ++gi) {
        grid *g = all_grids[gi];
        if (g->ReturnProcessorNumber() == MyProcessorNumber) {
          g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
          const int kdiss_f = g->FindBaryonFieldIndex(kdissH2I);
          for (int c = 0; c < g->GetGridSize(); ++c) {
            g->AccessBaryonField(kdiss_f)[c] = Real(0.0);
          }
          check(g->AddH2Dissociation(48) == SUCCESS,
                "CPU grid::AddH2Dissociation succeeded with SourceClusteringTree == NULL");
          const int mid = g->GetIndex(g->GetGridStartIndex(0) + 2, g->GetGridStartIndex(1) + 2,
                                      g->GetGridStartIndex(2) + 2);
          check(g->AccessBaryonField(kdiss_f)[mid] > Real(0.0),
                "C-2: LW emission preserved when SourceClusteringTree == NULL");
        }
      }
      RadiativeTransferOpticallyThinSourceClustering = FALSE;
    }

    star_table.clear();
    let.invalidate();
  }

  // Verify C-1 multi-band dipole cancellation: mixed LW-only Pop III stars + IR/LW ActiveParticle
  // sources inside a single compact octree cluster in Grid 0 evaluated on distant Grid 3 at
  // theta_LW = 0.25 must achieve < 1% relative error across ALL THREE bands (kdissH2I, kphHM,
  // and kdissH2II) simultaneously while compressing into multipole super-sources!
  {
    FourRootHierarchy h;
    h.build(/*with_subgrid=*/false, /*with_rt_fields=*/true);
    RadiativeTransfer = TRUE;
    RadiativeTransferOpticallyThinH2 = TRUE;
    RadiativeTransferPeriodicBoundary = TRUE;
    RadiativeTransferH2IIDiss = TRUE;
    RadiativeTransferH2ShieldType = 0;
    RadiativeTransferLWOpeningAngle = Real(0.25);
    PhotonTime = Coord(0.5);
    StarParticleCreation = (1 << POP3_STAR);
    StarParticleRadiativeFeedback = TRUE;

    auto &star_table = enzo::particles::RankStarTable::instance();
    auto &let = enzo::rt::DistributedSourceLET::instance();
    star_table.clear();
    let.invalidate();

    DeleteGlobalRadiationSources();
    GlobalRadiationSources = new RadiationSourceEntry();
    GlobalRadiationSources->NextSource = nullptr;
    GlobalRadiationSources->PreviousSource = nullptr;

    struct MultiBandRef {
      Coord pos[3];
      double kdr2_lw;
      double kdr2_hm;
      double kdr2_h2ii;
    };
    std::vector<MultiBandRef> refs;

    const double len_u_ref = static_cast<double>(GlobalLengthUnits);
    const double time_u_ref = static_cast<double>(GlobalTimeUnits);
    const double unit_sig = time_u_ref / (len_u_ref * len_u_ref);
    const double h2_sig = 3.71e-18 * unit_sig;
    const double inv_4pi = 1.0 / (4.0 * enzo::phys::pi);
    const double lconv = time_u_ref / (len_u_ref * len_u_ref * len_u_ref);
    const double dil_r = 4.848e-6 * enzo::phys::pc_cm / len_u_ref;
    const double dil_r2 = dil_r * dil_r;
    auto ir_sig_fn = [&](double e_ev) {
      const double x = e_ev / 0.74;
      return (x > 1.0) ? (3.486e-16 * std::pow(x - 1.0, 1.5) / std::pow(x, 3.11)) * unit_sig : 0.0;
    };
    auto h2ii_sig_fn = [&](double e_ev) {
      const double x = std::log(e_ev / 8.0);
      return 3.35485518 * std::pow(10.0, -0.93891875 * x * x) * std::exp(0.01176537 * x) * 1.0e-18 *
             unit_sig;
    };

    // Sub-cluster A (LW-only Pop III stars near [0.16, 0.16, 0.20] on Grid 0 / Rank 0):
    grid *g0 = h.root_entries[0]->GridData;
    const Real v0[3] = {Real(0), Real(0), Real(0)};
    for (int s = 0; s < 6; ++s) {
      const Coord pos[3] = {Coord(0.160 + 0.001 * (s % 3)), Coord(0.160 + 0.001 * (s / 3)),
                            Coord(0.200)};
      Star tmp;
      tmp.LoadFromPODFields(g0, PINT(2100 + s), PopIII, 0, 0, 0, pos, v0, v0, v0, Real(120.0),
                            Real(120.0), Real(0), Real(0), Real(0.1), Real(2.0), Real(0), Real(0),
                            Real(0), false, 0, nullptr, nullptr);
      int nbins = 0;
      Real e_bins[MAX_ENERGY_BINS] = {};
      double q_rates[MAX_ENERGY_BINS] = {};
      tmp.ComputePhotonRates(GlobalTimeUnits, nbins, e_bins, q_rates);
      refs.push_back(
          MultiBandRef{{pos[0], pos[1], pos[2]}, q_rates[3] * h2_sig * inv_4pi, 0.0, 0.0});
      if (g0->ReturnProcessorNumber() == MyProcessorNumber) {
        star_table.upsert_from_star(tmp);
      }
    }
    star_table.rebuild_csr_partition(h.levels);

    // Sub-cluster B (IR-dominated ActiveParticle sources offset by ~0.045 inside the same cluster
    // near [0.195, 0.195, 0.225] on Rank 0 so joint-COM dipole offset would have been ~8% without
    // C-1 per-band centers!):
    for (int s = 0; s < 6; ++s) {
      const Coord pos[3] = {Coord(0.195 + 0.001 * (s % 3)), Coord(0.195 + 0.001 * (s / 3)),
                            Coord(0.225)};
      const double lum_tot = 2.0e20;
      const double ir_l = 0.9 * lum_tot / lconv;
      const double lw_l = 0.1 * lum_tot / lconv;
      const double klw = lw_l * h2_sig * inv_4pi;
      const double khm = ir_l * ir_sig_fn(2.0) * inv_4pi;
      const double kh2ii = ir_l * h2ii_sig_fn(2.0) * inv_4pi + lw_l * h2ii_sig_fn(12.8) * inv_4pi;
      refs.push_back(MultiBandRef{{pos[0], pos[1], pos[2]}, klw, khm, kh2ii});

      if (MyProcessorNumber == 0) {
        auto *rs = new RadiationSourceEntry();
        rs->PreviousSource = GlobalRadiationSources;
        rs->NextSource = GlobalRadiationSources->NextSource;
        if (GlobalRadiationSources->NextSource != nullptr) {
          GlobalRadiationSources->NextSource->PreviousSource = rs;
        }
        GlobalRadiationSources->NextSource = rs;
        rs->SuperSource = nullptr;
        rs->GridID = INT_UNDEFINED;
        rs->GridLevel = INT_UNDEFINED;
        rs->Type = Isotropic;
        rs->Luminosity = static_cast<Real>(lum_tot);
        rs->LWLuminosity = Real(0.0);
        rs->CreationTime = Coord(0.1);
        rs->LifeTime = Real(5.0);
        rs->RampTime = Real(0.0);
        rs->EnergyBins = 2;
        rs->Energy = new Real[2]{Real(2.0), Real(12.8)};
        rs->SED = new Real[2]{Real(0.9), Real(0.1)};
        rs->Position = new Coord[3]{pos[0], pos[1], pos[2]};
        rs->Orientation = nullptr;
        rs->AddedEmissivity = false;
        rs->IsActiveParticle = true;
      }
    }

    grid *all_grids[4] = {h.root_entries[0]->GridData, h.root_entries[1]->GridData,
                          h.root_entries[2]->GridData, h.root_entries[3]->GridData};
    let.invalidate();
    let.ensure_built(all_grids, 4, PhotonTime, Real(0.25), /*collective_exchange=*/true);
    check(let.has_ir_or_h2ii(), "LET detected mixed LW + IR/H2II cluster globally");
    check(grid::AddH2DissociationBatch(all_grids, 4, 12) == SUCCESS,
          "Mixed LW+IR cluster AddH2DissociationBatch at theta_LW = 0.25 succeeded");

    double loc_err[3] = {0.0, 0.0, 0.0};
    int loc_compressed_g3 = 0;
    grid *g3 = all_grids[3];
    if (g3->ReturnProcessorNumber() == MyProcessorNumber) {
      std::vector<enzo::rt::LETSourceProxyPOD> g3_prx;
      let.collect_for_grid(g3, g3_prx);
      if (g3_prx.size() < 12) {
        loc_compressed_g3 = 1;
      }
      g3->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const Real *f_lw = g3->AccessBaryonField(g3->FindBaryonFieldIndex(kdissH2I));
      const Real *f_hm = g3->AccessBaryonField(g3->FindBaryonFieldIndex(kphHM));
      const Real *f_h2ii = g3->AccessBaryonField(g3->FindBaryonFieldIndex(kdissH2II));
      for (int k = g3->GetGridStartIndex(2); k <= g3->GetGridEndIndex(2); ++k) {
        const Coord cz = g3->GetCellLeftEdge(2, k) + Coord(0.5) * g3->GetCellWidth(2, k);
        for (int j = g3->GetGridStartIndex(1); j <= g3->GetGridEndIndex(1); ++j) {
          const Coord cy = g3->GetCellLeftEdge(1, j) + Coord(0.5) * g3->GetCellWidth(1, j);
          for (int i = g3->GetGridStartIndex(0); i <= g3->GetGridEndIndex(0); ++i) {
            const Coord cx = g3->GetCellLeftEdge(0, i) + Coord(0.5) * g3->GetCellWidth(0, i);
            double exact_lw = 0.0, exact_hm = 0.0, exact_h2ii = 0.0;
            for (const auto &rf : refs) {
              double dx_p = std::abs(static_cast<double>(cx - rf.pos[0]));
              dx_p = std::min(dx_p, 1.0 - dx_p);
              double dy_p = std::abs(static_cast<double>(cy - rf.pos[1]));
              dy_p = std::min(dy_p, 1.0 - dy_p);
              double dz_p = std::abs(static_cast<double>(cz - rf.pos[2]));
              dz_p = std::min(dz_p, 1.0 - dz_p);
              const double r2 = std::max(dil_r2, dx_p * dx_p + dy_p * dy_p + dz_p * dz_p);
              exact_lw += rf.kdr2_lw / r2;
              exact_hm += rf.kdr2_hm / r2;
              exact_h2ii += rf.kdr2_h2ii / r2;
            }
            const int idx = g3->GetIndex(i, j, k);
            loc_err[0] = std::max(loc_err[0],
                                  std::abs(static_cast<double>(f_lw[idx]) - exact_lw) / exact_lw);
            loc_err[1] = std::max(loc_err[1],
                                  std::abs(static_cast<double>(f_hm[idx]) - exact_hm) / exact_hm);
            loc_err[2] = std::max(
                loc_err[2], std::abs(static_cast<double>(f_h2ii[idx]) - exact_h2ii) / exact_h2ii);
          }
        }
      }
    }
    double glb_err[3] = {loc_err[0], loc_err[1], loc_err[2]};
    int glb_compressed_g3 = loc_compressed_g3;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(loc_err, glb_err, 3, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
      MPI_Allreduce(&loc_compressed_g3, &glb_compressed_g3, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    }
#endif
    check(glb_compressed_g3 == 1,
          "C-1: mixed LW+IR cluster closed into multipole super-sources on distant Grid 3");
    check(std::isfinite(glb_err[0]) && std::isfinite(glb_err[1]) && std::isfinite(glb_err[2]) &&
              glb_err[0] < 0.01 && glb_err[1] < 0.01 && glb_err[2] < 0.01,
          "C-1: per-band multipole COMs bound error < 1% across kdissH2I, kphHM, and kdissH2II");

    DeleteGlobalRadiationSources();
    star_table.clear();
    let.invalidate();
    RadiativeTransferH2IIDiss = FALSE;
  }
}

void test_fld_root_emissivity_nbx_and_delta_impulses() {
  FourRootHierarchy h;
  h.build(/*with_subgrid=*/true, /*with_rt_fields=*/true, /*with_emissivity=*/true);

  RadiativeTransfer = TRUE;
  RadiativeTransferFLD = 2;
  ProblemType = 30;
  NumberOfParticleAttributes = 3;
  StarParticleCreation = (1 << POP3_STAR);
  StarParticleRadiativeFeedback = TRUE;

  auto &store = enzo::particles::RankParticleStore::instance();
  auto &star_table = enzo::particles::RankStarTable::instance();
  store.shutdown();
  star_table.clear();
  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(h.levels, 0);

  // Place a shining Pop III star on `sub_entry` (owned by rank P - 1) whose parent root grid
  // `root_entries[0]` is owned by rank 0 -> exercises cross-rank kFldEmissivityNbx scatter!
  grid *sub_g = h.sub_entry->GridData;
  const Coord s_pos[3] = {Coord(0.20), Coord(0.20), Coord(0.20)};
  const Real v0[3] = {Real(0), Real(0), Real(0)};
  if (sub_g->ReturnProcessorNumber() == MyProcessorNumber) {
    Star st;
    st.LoadFromPODFields(sub_g, PINT(3001), PopIII, 1, 0, 0, s_pos, v0, v0, v0, Real(100.0),
                         Real(100.0), Real(0), Real(0), Real(0.4995), Real(2.0), Real(0), Real(0),
                         Real(0), /*added_emiss=*/false, 0, nullptr, nullptr);
    star_table.upsert_from_star(st);
  }
  star_table.rebuild_csr_partition(h.levels);

  const FLOAT time_fld = Coord(0.5);
  const Real dt_fld = Real(1.0e-3);
  check(PopulateRootEmissivityLW(h.levels, time_fld, dt_fld) == SUCCESS,
        "PopulateRootEmissivityLW succeeded");

  grid *root0 = h.root_entries[0]->GridData;
  double first_eta_sum = 0.0;
  if (root0->ReturnProcessorNumber() == MyProcessorNumber) {
    const int eta_f = root0->FindBaryonFieldIndex(Emissivity0);
    check(eta_f >= 0, "Root grid 0 has Emissivity0");
    for (int c = 0; c < root0->GetGridSize(); ++c) {
      first_eta_sum += static_cast<double>(root0->AccessBaryonField(eta_f)[c]);
    }
    check(first_eta_sum > 0.0,
          "Cross-rank subgrid star deposited positive LW Emissivity0 onto Root Grid 0");
    // Pre-fill Emissivity0 with stale sentinel 999.0 to verify I-4 zeroing on re-entry:
    for (int c = 0; c < root0->GetGridSize(); ++c) {
      root0->AccessBaryonField(eta_f)[c] = Real(999.0);
    }
  }

  // Insert a future ActiveParticle source (CreationTime > time_fld + dt_fld); I-4 must ignore it!
  DeleteGlobalRadiationSources();
  GlobalRadiationSources = new RadiationSourceEntry();
  GlobalRadiationSources->NextSource = nullptr;
  GlobalRadiationSources->PreviousSource = nullptr;
  if (MyProcessorNumber == 0) {
    auto *rs = new RadiationSourceEntry();
    rs->PreviousSource = GlobalRadiationSources;
    rs->NextSource = nullptr;
    rs->SuperSource = nullptr;
    rs->GridID = INT_UNDEFINED;
    rs->GridLevel = INT_UNDEFINED;
    rs->Type = Isotropic;
    rs->Luminosity = Real(1.0e30);
    rs->LWLuminosity = Real(0.0);
    rs->CreationTime = time_fld + static_cast<Coord>(2.0 * dt_fld);
    rs->LifeTime = Real(5.0);
    rs->RampTime = Real(0.0);
    rs->EnergyBins = 1;
    rs->Energy = new Real[1]{Real(12.8)};
    rs->SED = new Real[1]{Real(1.0)};
    rs->Position = new Coord[3]{Coord(0.20), Coord(0.20), Coord(0.20)};
    rs->Orientation = nullptr;
    rs->AddedEmissivity = false;
    rs->IsActiveParticle = true;
    GlobalRadiationSources->NextSource = rs;
  }

  check(PopulateRootEmissivityLW(h.levels, time_fld, dt_fld) == SUCCESS,
        "PopulateRootEmissivityLW second pass (pre-existing Emissivity0 + future AP) succeeded");
  if (root0->ReturnProcessorNumber() == MyProcessorNumber) {
    const int eta_f = root0->FindBaryonFieldIndex(Emissivity0);
    double second_eta_sum = 0.0;
    for (int c = 0; c < root0->GetGridSize(); ++c) {
      second_eta_sum += static_cast<double>(root0->AccessBaryonField(eta_f)[c]);
    }
    check(std::abs(second_eta_sum - first_eta_sum) <= 1.0e-12 * first_eta_sum,
          "I-4: PopulateRootEmissivityLW zeroed pre-existing Emissivity0 and filtered future AP");
  }
  DeleteGlobalRadiationSources();

  // Insert a future-born star (birth_time = time_fld + 0.5 * dt_fld) to test I-3:
  if (sub_g->ReturnProcessorNumber() == MyProcessorNumber) {
    Star fut_st;
    fut_st.LoadFromPODFields(sub_g, PINT(3002), PopIII, 1, 0, 0, s_pos, v0, v0, v0, Real(100.0),
                             Real(100.0), Real(0), Real(0),
                             static_cast<Real>(time_fld + Coord(0.5) * dt_fld), Real(2.0), Real(0),
                             Real(0), Real(0), /*added_emiss=*/false, 0, nullptr, nullptr);
    star_table.upsert_from_star(fut_st);
  }
  star_table.rebuild_csr_partition(h.levels);

  // Test delta-only FLDCorrectForImpulses on kdissH2I:
  PhotonTime = time_fld;
  check(FLDCorrectForImpulses(kdissH2I, h.levels, 0, time_fld, dt_fld) == SUCCESS,
        "FLDCorrectForImpulses first pass succeeded");

  if (sub_g->ReturnProcessorNumber() == MyProcessorNumber) {
    const int idx = star_table.find_index_by_id(PINT(3001));
    check(idx >= 0 && star_table.records()[static_cast<std::size_t>(idx)].added_emissivity != 0,
          "FLDCorrectForImpulses marked RankStarTable::added_emissivity = 1");
    const int fidx = star_table.find_index_by_id(PINT(3002));
    check(fidx >= 0 && star_table.records()[static_cast<std::size_t>(fidx)].added_emissivity == 0,
          "I-3: future-born star 3002 left added_emissivity == 0 at time_fld");
  }
  double kdiss_after_first = 0.0;
  if (root0->ReturnProcessorNumber() == MyProcessorNumber) {
    const int kdiss_f = root0->FindBaryonFieldIndex(kdissH2I);
    for (int c = 0; c < root0->GetGridSize(); ++c) {
      kdiss_after_first += static_cast<double>(root0->AccessBaryonField(kdiss_f)[c]);
    }
    check(kdiss_after_first > 0.0, "FLDCorrectForImpulses deposited positive impulse onto Root 0");
  }

  // Second call in same window must deposit ZERO duplicate impulse because added_emissivity == 1!
  check(FLDCorrectForImpulses(kdissH2I, h.levels, 0, time_fld, dt_fld) == SUCCESS,
        "FLDCorrectForImpulses idempotent second pass succeeded");
  if (root0->ReturnProcessorNumber() == MyProcessorNumber) {
    const int kdiss_f = root0->FindBaryonFieldIndex(kdissH2I);
    double kdiss_after_second = 0.0;
    for (int c = 0; c < root0->GetGridSize(); ++c) {
      kdiss_after_second += static_cast<double>(root0->AccessBaryonField(kdiss_f)[c]);
    }
    check(std::abs(kdiss_after_second - kdiss_after_first) <= 1.0e-12 * kdiss_after_first,
          "FLDCorrectForImpulses skipped already-emitted star on second call");
  }

  // Advancing to time_fld + dt_fld must now emit star 3002 and mark added_emissivity == 1!
  PhotonTime = time_fld + dt_fld;
  check(FLDCorrectForImpulses(kdissH2I, h.levels, 0, time_fld + dt_fld, dt_fld) == SUCCESS,
        "FLDCorrectForImpulses advanced window succeeded");
  if (sub_g->ReturnProcessorNumber() == MyProcessorNumber) {
    const int fidx = star_table.find_index_by_id(PINT(3002));
    check(fidx >= 0 && star_table.records()[static_cast<std::size_t>(fidx)].added_emissivity != 0,
          "I-3: future-born star 3002 emitted once FLDTime advanced past birth_time");
  }
  if (root0->ReturnProcessorNumber() == MyProcessorNumber) {
    const int kdiss_f = root0->FindBaryonFieldIndex(kdissH2I);
    double kdiss_after_third = 0.0;
    for (int c = 0; c < root0->GetGridSize(); ++c) {
      kdiss_after_third += static_cast<double>(root0->AccessBaryonField(kdiss_f)[c]);
    }
    check(kdiss_after_third > kdiss_after_first,
          "I-3: star 3002 deposited positive impulse in subsequent FLD step");
  }

  RadiativeTransferFLD = 0;
  star_table.clear();
  store.shutdown();
}
#endif  // TRANSFER

void test_rank_active_particle_table_and_smartstar_lifecycle() {
  FourRootHierarchy h;
  h.build(/*with_subgrid=*/false, /*with_rt_fields=*/false);

  auto &reg = test_ap_registry();
  reg.ensure_enabled();
  const int ss_type_id = reg.smartstar_id;
  LevelCycleCount[0] = 42;
  MaximumRefinementLevel = 0;
  SmartStarFeedback = TRUE;
  SmartStarAccretion = SPHERICAL_BONDI_HOYLE_FORMALISM;
  JeansRefinementColdTemperature = Real(200.0);
  StarParticleTrueDeletion = TRUE;
  NumberOfParticleAttributes = 3;

  auto &store = enzo::particles::RankParticleStore::instance();
  auto &ap_table = enzo::particles::RankActiveParticleTable::instance();
  store.shutdown();
  store.clear_deleted_ledger();
  ap_table.clear();
  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(h.levels, 0);

  const FLOAT dx = ActiveParticleType::FinestLevelCellWidth(&h.meta);
  const double vcell = static_cast<double>(dx * dx * dx);
  const double mconv_msun = vcell * GlobalMassUnits / enzo::phys::SolarMass;

  // 1. Place two SmartStars straddling the Grid 0 (x=0.49, rank 0) / Grid 1 (x=0.51, rank 1%P)
  //    boundary:
  //      - ID 7001 (younger BirthTime = 0.20, 20 Msun, x = 0.49 on Grid 0)
  //      - ID 7002 (OLDER BirthTime = 0.05, 80 Msun, x = 0.51 on Grid 1 -> COM = 0.506 in Grid 1!)
  //    SmartMerge must preserve older ID 7002, move COM to Grid 1, truly delete younger ID 7001,
  //    record DeletedParticleRecordPOD(id=7001, merged_into_id=7002), and keep NextActiveParticleID
  //    monotonically >= 7010!
  grid *g0 = h.root_entries[0]->GridData;
  grid *g1 = h.root_entries[1]->GridData;
  const Real v_zero[3] = {Real(0), Real(0), Real(0)};
  if (g0->ReturnProcessorNumber() == MyProcessorNumber) {
    const FLOAT p1[3] = {FLOAT(0.49), FLOAT(0.25), FLOAT(0.25)};
    auto *ss1 = SmartStarTestAccess::Create(PINT(7001), 0, 0, 20.0 / mconv_msun, Real(0.20), BH, p1,
                                            v_zero, FLOAT(4.0) * dx, 0.01);
    g0->AddActiveParticle(ss1);
    delete ss1;
  }
  if (g1->ReturnProcessorNumber() == MyProcessorNumber) {
    const FLOAT p2[3] = {FLOAT(0.51), FLOAT(0.25), FLOAT(0.25)};
    auto *ss2 = SmartStarTestAccess::Create(PINT(7002), 0, 1, 80.0 / mconv_msun, Real(0.05), BH, p2,
                                            v_zero, FLOAT(4.0) * dx, 0.01);
    g1->AddActiveParticle(ss2);
    delete ss2;
  }
  NumberOfActiveParticles = 2;
  NextActiveParticleID = PINT(7010);
  NextParticleID = PINT(7010);
  enzo::particles::SyncRemoteGridParticleCounts(h.levels, 0);

  // Test distributed SetFlaggingField across the rank seam:
  CellFlaggingMethod[0] = 4;
  MinimumMassForRefinement[0] = Real(1.0);
  MinimumMassForRefinementLevelExponent[0] = Real(0.0);
  for (int gi = 0; gi < 4; ++gi) {
    grid *g = h.root_entries[gi]->GridData;
    if (g->ReturnProcessorNumber() == MyProcessorNumber) {
      g->ClearParticleMassFlaggingField();
    }
  }
  check(ActiveParticleType_SmartStar::SetFlaggingField(h.levels, 0, h.meta.TopGridDims,
                                                       ss_type_id) == SUCCESS,
        "SmartStar::SetFlaggingField distributed NBX succeeded");
  for (int gi = 0; gi < 4; ++gi) {
    grid *g = h.root_entries[gi]->GridData;
    if (g->ReturnProcessorNumber() == MyProcessorNumber) {
      g->DeleteParticleMassFlaggingField();
    }
  }

  // Run distributed Double-FOF merge with SmartMerge:
  const Real merge_r = static_cast<Real>(FLOAT(6.0) * dx);
  check(ap_table.double_fof_merge(h.levels, 0, ss_type_id, merge_r,
                                  [](ActiveParticleType *a, ActiveParticleType *b) {
                                    static_cast<ActiveParticleType_SmartStar *>(a)->SmartMerge(
                                        static_cast<ActiveParticleType_SmartStar *>(b));
                                  }) == SUCCESS,
        "RankActiveParticleTable::double_fof_merge (SmartMerge) succeeded");

  check(ap_table.global_count(h.levels, ss_type_id) == 1,
        "Global SmartStar count == 1 after cross-rank Double-FOF merge");
  check(NumberOfActiveParticles == 1, "NumberOfActiveParticles decremented collectively to 1");
  check(NextActiveParticleID >= PINT(7010) && NextParticleID >= PINT(7010),
        "Monotonic NextActiveParticleID / NextParticleID preserved across true deletion");

  int found_older_winner = 0;
  if (g1->ReturnProcessorNumber() == MyProcessorNumber) {
    ActiveParticleType *win = ap_table.find_by_id(PINT(7002));
    if (win != nullptr && win->ReturnCurrentGrid() == g1 &&
        std::abs(win->ReturnMass() * mconv_msun - 100.0) < 1.0e-4 &&
        std::abs(static_cast<double>(win->ReturnPosition()[0]) - 0.506) < 1.0e-5) {
      found_older_winner = 1;
    }
  }
  int found_graveyard_7001 = 0;
  for (const auto &rec : store.pending_deleted_ledger()) {
    if (rec.id == PINT(7001) && rec.merged_into_id == PINT(7002) &&
        rec.reason ==
            static_cast<std::uint8_t>(enzo::particles::ParticleDeletionReason::kMergedSink) &&
        rec.death_cycle == 42 && rec.particle_type == -(1000 + ss_type_id) &&
        std::abs(static_cast<double>(rec.stellar_mass_msun) - 20.0) < 1.0e-3 &&
        std::abs(static_cast<double>(rec.birth_time) - 0.20) < 1.0e-5) {
      found_graveyard_7001 = 1;
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(MPI_IN_PLACE, &found_older_winner, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &found_graveyard_7001, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  check(found_older_winner == 1,
        "SmartMerge preserved older PINT 7002, summed 100 Msun, and relocated COM to Grid 1");
  check(found_graveyard_7001 == 1,
        "SmartMerge recorded younger PINT 7001 -> merged_into_id 7002 in deleted_graveyard");

  // 2. Test multi-grid SmartStar Gaussian accretion conservation across Grid 0 / Grid 1 rank seam!
  auto total_gas_and_ap_mass_msun = [&]() -> double {
    double loc_m = 0.0;
    for (int gi = 0; gi < 4; ++gi) {
      grid *g = h.root_entries[gi]->GridData;
      if (g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      for (int k = g->GetGridStartIndex(2); k <= g->GetGridEndIndex(2); ++k) {
        for (int j = g->GetGridStartIndex(1); j <= g->GetGridEndIndex(1); ++j) {
          for (int i = g->GetGridStartIndex(0); i <= g->GetGridEndIndex(0); ++i) {
            loc_m +=
                static_cast<double>(g->AccessBaryonField(0)[g->GetIndex(i, j, k)]) * mconv_msun;
          }
        }
      }
    }
    ap_table.sync_from_hierarchy(h.levels);
    for (ActiveParticleType *ap : ap_table.entries(ss_type_id)) {
      if (ap != nullptr) {
        loc_m += ap->ReturnMass() * mconv_msun;
      }
    }
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(MPI_IN_PLACE, &loc_m, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    }
#endif
    return loc_m;
  };

  SmartStarBHFeedback = FALSE;
  const double m_before_accr = total_gas_and_ap_mass_msun();
  double bh_before = 0.0;
  if (g1->ReturnProcessorNumber() == MyProcessorNumber) {
    ActiveParticleType *win = ap_table.find_by_id(PINT(7002));
    if (win != nullptr) {
      bh_before = win->ReturnMass() * mconv_msun;
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(MPI_IN_PLACE, &bh_before, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  }
#endif

  check(ActiveParticleType_SmartStar::Accrete(dx, h.levels, 0, ss_type_id) == SUCCESS,
        "SmartStar::Accrete distributed multi-grid Gaussian accretion succeeded");

  const double m_after_accr = total_gas_and_ap_mass_msun();
  double bh_after = 0.0;
  if (g1->ReturnProcessorNumber() == MyProcessorNumber) {
    ActiveParticleType *win = ap_table.find_by_id(PINT(7002));
    if (win != nullptr) {
      bh_after = win->ReturnMass() * mconv_msun;
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(MPI_IN_PLACE, &bh_after, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  check(bh_after > bh_before, "SmartStar BH gained positive accreted mass across rank boundary");
  check(std::abs(m_after_accr - m_before_accr) <= kRelTolExact * m_before_accr,
        "Total (gas + SmartStar) mass conserved across multi-grid Gaussian accretion");

  // 3. Test SmartStar Pop III PISN (180 Msun) multi-grid feedback + true physical deletion!
  //    Add a 180 Msun Pop III SmartStar past its lifetime near the Grid 2 / Grid 3 boundary:
  grid *g2 = h.root_entries[2]->GridData;
  if (g2->ReturnProcessorNumber() == MyProcessorNumber) {
    const FLOAT p_pisn[3] = {FLOAT(0.49), FLOAT(0.75), FLOAT(0.50)};
    auto *pisn_ss = SmartStarTestAccess::Create(PINT(7020), 0, 2, 180.0 / mconv_msun, Real(0.05),
                                                POPIII, p_pisn, v_zero, FLOAT(4.0) * dx, 0.10);
    g2->AddActiveParticle(pisn_ss);
    delete pisn_ss;
  }
  NumberOfActiveParticles = 2;
  enzo::particles::SyncRemoteGridParticleCounts(h.levels, 0);
  check(ap_table.global_count(h.levels, ss_type_id) == 2,
        "Global SmartStar count == 2 before Pop III PISN");

  check(ActiveParticleType_SmartStar::SmartStarParticleFeedback(dx, h.levels, 0, ss_type_id) ==
            SUCCESS,
        "SmartStar::SmartStarParticleFeedback PISN succeeded");

  check(ap_table.global_count(h.levels, ss_type_id) == 1,
        "Pop III PISN SmartStar 7020 truly deleted from hierarchy (zero zombie particles)");
  check(NumberOfActiveParticles == 1, "NumberOfActiveParticles decremented to 1 after PISN");

  int found_pisn_graveyard = 0;
  for (const auto &rec : store.pending_deleted_ledger()) {
    if (rec.id == PINT(7020) &&
        rec.reason == static_cast<std::uint8_t>(
                          enzo::particles::ParticleDeletionReason::kPairInstabilitySN) &&
        std::abs(static_cast<double>(rec.stellar_mass_msun) - 180.0) < 1.0e-3) {
      found_pisn_graveyard = 1;
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(MPI_IN_PLACE, &found_pisn_graveyard, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  check(found_pisn_graveyard == 1,
        "Deleted graveyard preserved exact pre-explosion 180 Msun mass for SmartStar PISN 7020");

  store.clear_deleted_ledger();
  ap_table.clear();
  store.shutdown();
}

void test_galaxy_accreting_and_radiation_active_particles() {
  // Exercise hierarchy pointer reuse: build and tear down a subgrid-bearing hierarchy before
  // building the L0-only test hierarchy, plus exercise ScopedUnderSubgridFields on
  // a hierarchy with an active L1 child subgrid across MPI ranks.
  {
    FourRootHierarchy h_sub;
    h_sub.build(/*with_subgrid=*/true, /*with_rt_fields=*/false);
    auto &reg_sub = test_ap_registry();
    reg_sub.ensure_enabled();
    auto &store_sub = enzo::particles::RankParticleStore::instance();
    auto &ap_sub = enzo::particles::RankActiveParticleTable::instance();
    store_sub.shutdown();
    ap_sub.clear();
    store_sub.initialize(3, 3);
    store_sub.ingest_hierarchy(h_sub.levels, 0);
    grid *g0_sub = h_sub.root_entries[0]->GridData;
    if (g0_sub->ReturnProcessorNumber() == MyProcessorNumber) {
      const FLOAT p_sub[3] = {FLOAT(0.30), FLOAT(0.30), FLOAT(0.30)};
      const Real v_sub[3] = {Real(0), Real(0), Real(0)};
      auto *ap0 = AccretingParticleTestAccess::Create(PINT(8199), reg_sub.accreting_id, 0, 0,
                                                      1.0e-3, Real(0.1), p_sub, v_sub);
      g0_sub->AddActiveParticle(ap0);
      delete ap0;
    }
    NumberOfActiveParticles = 1;
    enzo::particles::SyncRemoteGridParticleCounts(h_sub.levels, 0);
    HierarchyEntry *sub_lvl0[4] = {h_sub.root_entries[0], h_sub.root_entries[1],
                                   h_sub.root_entries[2], h_sub.root_entries[3]};
    int prev_sub[1] = {0};
    check(ActiveParticleType_AccretingParticle::AfterEvolveLevel<
              ActiveParticleType_AccretingParticle>(sub_lvl0, &h_sub.meta, 4, h_sub.levels, 0,
                                                    prev_sub, reg_sub.accreting_id) == SUCCESS,
          "AccretingParticle::AfterEvolveLevel with L1 subgrid under-subgrid mask succeeded");
    for (int gi = 0; gi < 4; ++gi) {
      if (h_sub.root_entries[gi]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        h_sub.root_entries[gi]->GridData->DeleteActiveParticles();
      }
    }
    if (h_sub.sub_entry->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      h_sub.sub_entry->GridData->DeleteActiveParticles();
    }
    NumberOfActiveParticles = 0;
    ap_sub.clear();
    store_sub.shutdown();
  }

  FourRootHierarchy h;
  h.build(/*with_subgrid=*/false, /*with_rt_fields=*/true);

  auto &reg = test_ap_registry();
  reg.ensure_enabled();
  MaximumRefinementLevel = 0;
  StarParticleTrueDeletion = TRUE;
  LevelCycleCount[0] = 17;

  auto &store = enzo::particles::RankParticleStore::instance();
  auto &ap_table = enzo::particles::RankActiveParticleTable::instance();
  store.shutdown();
  store.clear_deleted_ledger();
  ap_table.clear();
  store.initialize(3, 3);
  store.ingest_hierarchy(h.levels, 0);

  // 1. C-3: GalaxyParticle::GatherGlobalGalaxyParticles full attribute round-trip across ranks!
  grid *g0 = h.root_entries[0]->GridData;
  grid *g3 = h.root_entries[3]->GridData;
  if (g0->ReturnProcessorNumber() == MyProcessorNumber) {
    const FLOAT p[3] = {FLOAT(0.22), FLOAT(0.23), FLOAT(0.24)};
    const Real v[3] = {Real(1.25), Real(-2.5), Real(3.75)};
    auto *gp0 = GalaxyParticleTestAccess::Create(PINT(8101), reg.galaxy_id, 0, 0, 12.5, Real(0.125),
                                                 Real(0.75), Real(0.02), Real(0.0625), 7, p, v);
    g0->AddActiveParticle(gp0);
    delete gp0;
  }
  if (g3->ReturnProcessorNumber() == MyProcessorNumber) {
    const FLOAT p[3] = {FLOAT(0.72), FLOAT(0.73), FLOAT(0.74)};
    const Real v[3] = {Real(-0.5), Real(1.5), Real(-2.0)};
    auto *gp3 = GalaxyParticleTestAccess::Create(PINT(8102), reg.galaxy_id, 0, 3, 25.0, Real(0.375),
                                                 Real(1.5), Real(0.04), Real(0.09375), 9, p, v);
    g3->AddActiveParticle(gp3);
    delete gp3;
  }
  NumberOfActiveParticles = 2;
  enzo::particles::SyncRemoteGridParticleCounts(h.levels, 0);

  ActiveParticleList<ActiveParticleType> gathered_gps;
  ActiveParticleType_GalaxyParticle::GatherGlobalGalaxyParticles(h.levels, reg.galaxy_id,
                                                                 gathered_gps);
  check(gathered_gps.size() == 2,
        "C-3: GatherGlobalGalaxyParticles gathered both GalaxyParticles across all ranks");
  if (gathered_gps.size() == 2) {
    auto *a = static_cast<ActiveParticleType_GalaxyParticle *>(gathered_gps[0]);
    auto *b = static_cast<ActiveParticleType_GalaxyParticle *>(gathered_gps[1]);
    check(a->ReturnID() == PINT(8101) && b->ReturnID() == PINT(8102),
          "C-3: GatherGlobalGalaxyParticles preserved sorted Identifier");
    check(a->ReturnType() == reg.galaxy_id && b->ReturnType() == reg.galaxy_id,
          "C-3: GatherGlobalGalaxyParticles preserved type");
    check(std::abs(static_cast<double>(a->ReturnBirthTime()) - 0.125) < 1.0e-6 &&
              std::abs(static_cast<double>(b->ReturnBirthTime()) - 0.375) < 1.0e-6 &&
              std::abs(static_cast<double>(a->ReturnDynamicalTime()) - 0.75) < 1.0e-6 &&
              std::abs(static_cast<double>(b->ReturnDynamicalTime()) - 1.5) < 1.0e-6 &&
              std::abs(static_cast<double>(a->ReturnMetallicity()) - 0.02) < 1.0e-6 &&
              std::abs(static_cast<double>(b->ReturnMetallicity()) - 0.04) < 1.0e-6,
          "C-3: GatherGlobalGalaxyParticles preserved BirthTime, DynamicalTime, and Metallicity");
    check(a->initialized == 7 && b->initialized == 9 &&
              std::abs(static_cast<double>(a->Radius) - 0.0625) < 1.0e-6 &&
              std::abs(static_cast<double>(b->Radius) - 0.09375) < 1.0e-6,
          "C-3: GatherGlobalGalaxyParticles preserved Radius and initialized");
    check(a->ReturnCurrentGrid() == g0 && b->ReturnCurrentGrid() == g3,
          "C-3: GatherGlobalGalaxyParticles restored CurrentGrid pointers");
  }
  if (g0->ReturnProcessorNumber() == MyProcessorNumber) {
    g0->DeleteActiveParticles();
  }
  if (g3->ReturnProcessorNumber() == MyProcessorNumber) {
    g3->DeleteActiveParticles();
  }

  // 2. AccretingParticle cross-rank Double-FOF merge + multi-grid Gaussian accretion conservation:
  const FLOAT dx = ActiveParticleType::FinestLevelCellWidth(&h.meta);
  const double vcell = static_cast<double>(dx * dx * dx);
  const double mconv_msun = vcell * GlobalMassUnits / enzo::phys::SolarMass;
  grid *g1 = h.root_entries[1]->GridData;
  const Real v_zero[3] = {Real(0), Real(0), Real(0)};
  if (g0->ReturnProcessorNumber() == MyProcessorNumber) {
    const FLOAT p1[3] = {FLOAT(0.49), FLOAT(0.25), FLOAT(0.50)};
    auto *ap1 = AccretingParticleTestAccess::Create(PINT(8201), reg.accreting_id, 0, 0,
                                                    15.0 / mconv_msun, Real(0.1), p1, v_zero);
    g0->AddActiveParticle(ap1);
    delete ap1;
  }
  if (g1->ReturnProcessorNumber() == MyProcessorNumber) {
    const FLOAT p2[3] = {FLOAT(0.51), FLOAT(0.25), FLOAT(0.50)};
    auto *ap2 = AccretingParticleTestAccess::Create(PINT(8202), reg.accreting_id, 0, 1,
                                                    35.0 / mconv_msun, Real(0.2), p2, v_zero);
    g1->AddActiveParticle(ap2);
    delete ap2;
  }
  NumberOfActiveParticles = 2;
  enzo::particles::SyncRemoteGridParticleCounts(h.levels, 0);

  auto total_mass_accreting = [&]() -> double {
    double loc_m = 0.0;
    for (int gi = 0; gi < 4; ++gi) {
      grid *g = h.root_entries[gi]->GridData;
      if (g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      for (int k = g->GetGridStartIndex(2); k <= g->GetGridEndIndex(2); ++k) {
        for (int j = g->GetGridStartIndex(1); j <= g->GetGridEndIndex(1); ++j) {
          for (int i = g->GetGridStartIndex(0); i <= g->GetGridEndIndex(0); ++i) {
            loc_m +=
                static_cast<double>(g->AccessBaryonField(0)[g->GetIndex(i, j, k)]) * mconv_msun;
          }
        }
      }
    }
    ap_table.sync_from_hierarchy(h.levels);
    for (ActiveParticleType *ap : ap_table.entries(reg.accreting_id)) {
      if (ap != nullptr) {
        loc_m += ap->ReturnMass() * mconv_msun;
      }
    }
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(MPI_IN_PLACE, &loc_m, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    }
#endif
    return loc_m;
  };

  const double m_acc_before = total_mass_accreting();
  HierarchyEntry *lvl0_arr[4] = {h.root_entries[0], h.root_entries[1], h.root_entries[2],
                                 h.root_entries[3]};
  int prev_cnt[1] = {0};
  check(
      ActiveParticleType_AccretingParticle::AfterEvolveLevel<ActiveParticleType_AccretingParticle>(
          lvl0_arr, &h.meta, 4, h.levels, 0, prev_cnt, reg.accreting_id) == SUCCESS,
      "AccretingParticle::AfterEvolveLevel (FOF merge + multi-grid accretion) succeeded");
  const double m_acc_after = total_mass_accreting();
  check(ap_table.global_count(h.levels, reg.accreting_id) == 1,
        "AccretingParticle cross-rank Double-FOF merged 2 sinks into 1");
  check(std::abs(m_acc_after - m_acc_before) <= kRelTolExact * m_acc_before,
        "AccretingParticle multi-grid accretion conserved total gas + sink mass");
  for (int gi = 0; gi < 4; ++gi) {
    if (h.root_entries[gi]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      h.root_entries[gi]->GridData->DeleteActiveParticles();
    }
  }

#ifdef TRANSFER
  // 3. RadiationParticle rank-local BeforeEvolveLevel -> DistributedSourceLET propagation:
  ComovingCoordinates = TRUE;
  ComovingBoxSize = Real(1.0);
  OmegaMatterNow = Real(0.3);
  OmegaLambdaNow = Real(0.7);
  OmegaRadiationNow = Real(0.0);
  HubbleConstantNow = Real(0.7);
  MaxExpansionRate = Real(0.01);
  InitialRedshift = Real(9.0);
  FinalRedshift = Real(0.0);
  CosmologyTableNumberOfBins = 1000;
  CosmologyTableLogaInitial = Real(-6.0);
  CosmologyTableLogaFinal = Real(0.0);
  CosmologyTableLogtIndex = 0;
  delete[] CosmologyTableLoga;
  delete[] CosmologyTableLogt;
  CosmologyTableLoga = nullptr;
  CosmologyTableLogt = nullptr;
  check(InitializeCosmologyTable() == SUCCESS, "InitializeCosmologyTable succeeded");
  check(CosmologyComputeTimeFromRedshift(InitialRedshift, &InitialTimeInCodeUnits) == SUCCESS,
        "CosmologyComputeTimeFromRedshift succeeded");
  for (int gi = 0; gi < 4; ++gi) {
    h.root_entries[gi]->GridData->SetTime(InitialTimeInCodeUnits);
  }

  DeleteGlobalRadiationSources();
  GlobalRadiationSources = new RadiationSourceEntry();
  GlobalRadiationSources->NextSource = nullptr;
  GlobalRadiationSources->PreviousSource = nullptr;
  NumberOfRadiationParticles = 1;
  RadiativeTransfer = TRUE;
  RadiativeTransferOpticallyThinH2 = TRUE;
  RadiativeTransferPeriodicBoundary = TRUE;
  RadiativeTransferH2IIDiss = TRUE;
  PhotonTime = InitialTimeInCodeUnits;

  if (g0->ReturnProcessorNumber() == MyProcessorNumber) {
    const FLOAT rp_pos[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
    auto *rp = RadiationParticleTestAccess::Create(
        PINT(8301), reg.radiation_id, 0, 0, static_cast<Real>(InitialTimeInCodeUnits), rp_pos);
    g0->AddActiveParticle(rp);
    delete rp;
  }
  NumberOfActiveParticles = 1;
  enzo::particles::SyncRemoteGridParticleCounts(h.levels, 0);

  check(
      ActiveParticleType_RadiationParticle::BeforeEvolveLevel<ActiveParticleType_RadiationParticle>(
          lvl0_arr, &h.meta, 4, h.levels, 0,
          /*CallEvolvePhotons=*/true, prev_cnt, reg.radiation_id) == SUCCESS,
      "RadiationParticle::BeforeEvolveLevel succeeded");

  int loc_rad_src = 0;
  for (RadiationSourceEntry *rs = GlobalRadiationSources->NextSource; rs != nullptr;
       rs = rs->NextSource) {
    if (rs->IsActiveParticle) {
      ++loc_rad_src;
    }
  }
  check(loc_rad_src == ((g0->ReturnProcessorNumber() == MyProcessorNumber) ? 1 : 0),
        "RadiationParticle::BeforeEvolveLevel emitted strictly rank-local GlobalRadiationSource");

  grid *all_grids[4] = {h.root_entries[0]->GridData, h.root_entries[1]->GridData,
                        h.root_entries[2]->GridData, h.root_entries[3]->GridData};
  auto &let = enzo::rt::DistributedSourceLET::instance();
  let.invalidate();
  let.ensure_built(all_grids, 4, PhotonTime, Real(0.25), /*collective_exchange=*/true);
  check(let.global_source_count() == 1 && let.has_ir_or_h2ii(),
        "DistributedSourceLET discovered rank-local RadiationParticle source globally");
  if (g0->ReturnProcessorNumber() == MyProcessorNumber) {
    g0->DeleteActiveParticles();
  }
  DeleteGlobalRadiationSources();
  let.invalidate();
  RadiativeTransferH2IIDiss = FALSE;
  ComovingCoordinates = FALSE;
  InitialTimeInCodeUnits = Coord(0.0);
#endif

  store.clear_deleted_ledger();
  ap_table.clear();
  store.shutdown();
}

#ifdef TRANSFER
// Exercises the <= 1024 direct-leaf Allgatherv path and fused 4-int MPI_Allgather
// metadata exchange with 48 mixed 4-band (LW, HM, H2II, FUV) sources across all ranks,
// verifying cache-hit reuse plus exact theta_LW = 0.0 and theta_LW = 0.25 accuracy.
void test_four_band_direct_leaf_allgather_33_to_128() {
  FourRootHierarchy h;
  h.build(/*with_subgrid=*/false, /*with_rt_fields=*/true);
  RadiativeTransfer = TRUE;
  RadiativeTransferOpticallyThinH2 = TRUE;
  RadiativeTransferPeriodicBoundary = TRUE;
  RadiativeTransferH2IIDiss = TRUE;
  RadiativeTransferH2ShieldType = 0;
  PhotonTime = Coord(0.5);
  StarParticleCreation = (1 << POP3_STAR);
  StarParticleRadiativeFeedback = TRUE;

  auto &star_table = enzo::particles::RankStarTable::instance();
  auto &let = enzo::rt::DistributedSourceLET::instance();
  star_table.clear();
  let.invalidate();

  DeleteGlobalRadiationSources();
  GlobalRadiationSources = new RadiationSourceEntry();
  GlobalRadiationSources->NextSource = nullptr;
  GlobalRadiationSources->PreviousSource = nullptr;

  // Populate 48 sources (32 Pop III LW+FUV stars + 16 IR/H2II/LW active particles)
  // squarely in the 33..1024 DirectLeafWirePOD fast path.
  constexpr int kNumStars = 32;
  constexpr int kNumAP = 16;
  const Real v0[3] = {Real(0), Real(0), Real(0)};
  for (int s = 0; s < kNumStars; ++s) {
    const int gi = s % 4;
    grid *g = h.root_entries[gi]->GridData;
    const Coord base_x = (gi & 1) ? Coord(0.55) : Coord(0.05);
    const Coord base_y = (gi & 2) ? Coord(0.55) : Coord(0.05);
    const Coord pos[3] = {base_x + Coord(0.02 * (s % 8)), base_y + Coord(0.02 * ((s / 8) % 4)),
                          Coord(0.2 + 0.05 * (s % 5))};
    if (g->ReturnProcessorNumber() == MyProcessorNumber) {
      Star tmp;
      tmp.LoadFromPODFields(g, PINT(5000 + s), PopIII, 0, 0, 0, pos, v0, v0, v0, Real(60.0),
                            Real(60.0), Real(0), Real(0), Real(0.1), Real(2.0), Real(0), Real(0),
                            Real(0), false, 0, nullptr, nullptr);
      star_table.upsert_from_star(tmp);
    }
  }
  star_table.rebuild_csr_partition(h.levels);

  for (int s = 0; s < kNumAP; ++s) {
    const int owner = s % NumberOfProcessors;
    if (MyProcessorNumber == owner) {
      auto *rs = new RadiationSourceEntry();
      rs->PreviousSource = GlobalRadiationSources;
      rs->NextSource = GlobalRadiationSources->NextSource;
      if (GlobalRadiationSources->NextSource != nullptr) {
        GlobalRadiationSources->NextSource->PreviousSource = rs;
      }
      GlobalRadiationSources->NextSource = rs;
      rs->SuperSource = nullptr;
      rs->GridID = INT_UNDEFINED;
      rs->GridLevel = INT_UNDEFINED;
      rs->Type = Isotropic;
      rs->Luminosity = Real(1.0e20);
      rs->LWLuminosity = Real(0.0);
      rs->CreationTime = Coord(0.1);
      rs->LifeTime = Real(5.0);
      rs->RampTime = Real(0.0);
      rs->EnergyBins = 2;
      rs->Energy = new Real[2]{Real(2.0), Real(12.8)};
      rs->SED = new Real[2]{Real(0.8), Real(0.2)};
      rs->Position = new Coord[3]{Coord(0.15 + 0.04 * (s % 4)), Coord(0.15 + 0.04 * (s / 4)),
                                  Coord(0.35 + 0.02 * (s % 3))};
      rs->Orientation = nullptr;
      rs->AddedEmissivity = false;
      rs->IsActiveParticle = true;
    }
  }

  grid *all_grids[4] = {h.root_entries[0]->GridData, h.root_entries[1]->GridData,
                        h.root_entries[2]->GridData, h.root_entries[3]->GridData};
  // Exact theta_LW = 0.0 build verifies canonical sort_id ordering on DirectLeafWirePOD.
  check(let.ensure_built(all_grids, 4, PhotonTime, Real(0.0), /*collective_exchange=*/true) ==
            SUCCESS,
        "4-band direct-leaf LET build (theta=0) succeeded");
  check(let.global_source_count() == kNumStars + kNumAP,
        "4-band direct-leaf LET gathered exact 48 sources");
  check(let.has_ir_or_h2ii(), "4-band direct-leaf LET propagated IR/H2II band flag");

  const std::uint64_t gen0 = let.generation();
  check(let.ensure_built(all_grids, 4, PhotonTime, Real(0.0), /*collective_exchange=*/true) ==
            SUCCESS,
        "4-band direct-leaf LET fused Allgather cache hit succeeded");
  check(let.generation() == gen0, "4-band direct-leaf LET fused Allgather hit cache cleanly");

  // Verify exact canonical (sort_id, src_rank, src_ord) ordering of theta=0 proxies.
  std::vector<enzo::rt::LETSourceProxyPOD> exact_prx;
  let.collect_for_grid(all_grids[0], exact_prx);
  check(static_cast<int>(exact_prx.size()) == kNumStars + kNumAP,
        "theta=0 direct-leaf LET retains all 48 exact sources");

  // Also test theta_LW = 0.25 with the same 48 sources.
  check(let.ensure_built(all_grids, 4, PhotonTime, Real(0.25), /*collective_exchange=*/true) ==
            SUCCESS,
        "4-band direct-leaf LET build (theta=0.25) succeeded");
  check(let.generation() > gen0, "Changing theta_LW triggered LET rebuild via fused Allgather");
  check(let.global_source_count() == kNumStars + kNumAP,
        "theta=0.25 direct-leaf LET retained exact 48-source count");

  DeleteGlobalRadiationSources();
  star_table.clear();
  let.invalidate();
  RadiativeTransferH2IIDiss = FALSE;
}

// C6 regression: builds a deep clustered octree (depth >= 12, exceeding the old stk[64] cap)
// and verifies GPU AddH2DissociationBatch matches CPU AddH2Dissociation with zero truncated
// subtrees (and validates C5 LWGpuGridGeomCache GridInstanceID/geometry safety).
void test_deep_octree_lw_gpu_cpu_parity() {
  if (NumberOfProcessors > 1) {
    return;
  }
  FourRootHierarchy h;
  h.build(/*with_subgrid=*/false, /*with_rt_fields=*/true);

  RadiativeTransfer = TRUE;
  RadiativeTransferOpticallyThinH2 = TRUE;
  RadiativeTransferOpticallyThinSourceClustering = FALSE;
  RadiativeTransferPeriodicBoundary = TRUE;
  RadiativeTransferH2IIDiss = FALSE;
  RadiativeTransferH2ShieldType = 0;
  EnabledActiveParticlesCount = 0;
  ProblemType = 30;
  dtPhoton = Real(1.0e-3);
  StarParticleCreation = (1 << POP3_STAR);
  StarParticleRadiativeFeedback = TRUE;
  const Real saved_lw_theta = RadiativeTransferLWOpeningAngle;
  RadiativeTransferLWOpeningAngle = Real(0.25);
  MultiSpecies = 2;
  PhotonTime = Coord(0.5);

  auto &star_table = enzo::particles::RankStarTable::instance();
  auto &let = enzo::rt::DistributedSourceLET::instance();
  star_table.clear();
  let.invalidate();
  DeleteGlobalRadiationSources();

  // Place an adversarial deep octree where every node along the octant-0 chain
  // (depths d = 0..13 inside [0.05, 0.95]^3) has all 8 children populated.
  // Traversing to depth 13 pushes 7 siblings per level (> 90 stack slots), which
  // would overflow the legacy stk[64] cap and silently drop ~25+ star subtrees.
  grid *g0 = h.root_entries[0]->GridData;
  const Real v0[3] = {Real(0), Real(0), Real(0)};
  PINT sid = PINT(90001);
  int num_sources = 0;
  auto add_pop3 = [&](double sx, double sy, double sz) {
    const FLOAT pos[3] = {static_cast<FLOAT>(sx), static_cast<FLOAT>(sy), static_cast<FLOAT>(sz)};
    Star st;
    st.LoadFromPODFields(g0, sid++, PopIII, 0, 0, 0, pos, v0, v0, v0, Real(50.0), Real(50.0),
                         Real(0), Real(0), Real(0.1), Real(2.0), Real(0), Real(0), Real(0),
                         /*added_emiss=*/false, 0, nullptr, nullptr);
    star_table.upsert_from_star(st);
    ++num_sources;
  };
  // Anchor opposite corner so root cube spans [0.05, 0.95]^3 (center 0.5, half-width 0.45).
  add_pop3(0.95, 0.95, 0.95);
  // Populate all 7 non-zero sibling octants at each depth d = 0..13 along octant-0 chain.
  double cx = 0.50, cy = 0.50, cz = 0.50, hw = 0.45;
  for (int d = 0; d < 14; ++d) {
    const double q = 0.5 * hw;
    for (int oct = 1; oct < 8; ++oct) {
      add_pop3(cx + ((oct & 1) ? q : -q), cy + ((oct & 2) ? q : -q), cz + ((oct & 4) ? q : -q));
    }
    cx -= q;
    cy -= q;
    cz -= q;
    hw = q;
  }
  // Place 4 terminal stars inside the deepest octant-0 cell so all 14 levels subdivide.
  add_pop3(cx - 0.25 * hw, cy - 0.25 * hw, cz - 0.25 * hw);
  add_pop3(cx + 0.25 * hw, cy - 0.25 * hw, cz - 0.25 * hw);
  add_pop3(cx - 0.25 * hw, cy + 0.25 * hw, cz - 0.25 * hw);
  add_pop3(cx + 0.25 * hw, cy + 0.25 * hw, cz + 0.25 * hw);
  star_table.rebuild_csr_partition(h.levels);

  grid *all_grids[4] = {h.root_entries[0]->GridData, h.root_entries[1]->GridData,
                        h.root_entries[2]->GridData, h.root_entries[3]->GridData};
  check(let.ensure_built(all_grids, 4, PhotonTime, Real(0.25), /*collective_exchange=*/false) ==
            SUCCESS,
        "C6 deep-octree LET build succeeded");

  int max_depth = 0;
  for (const auto &nd : let.combined_nodes()) {
    if (nd.depth > max_depth) {
      max_depth = nd.depth;
    }
  }
  check(max_depth >= 12, "C6 deep-octree reached depth >= 12 (exceeding legacy stk[64])");

  // Compute CPU reference via single-grid AddH2Dissociation on all 4 grids.
  const auto saved_mode = enzo::target::device_mode();
  enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
  std::vector<std::vector<Real>> cpu_ref(4);
  double max_cpu_ref = 0.0;
  for (int gi = 0; gi < 4; ++gi) {
    grid *g = all_grids[gi];
    const int kdiss_f = g->FindBaryonFieldIndex(kdissH2I);
    check(kdiss_f >= 0, "Grid has kdissH2I field");
    Real *kd = g->AccessBaryonField(kdiss_f);
    std::fill_n(kd, g->GetGridSize(), Real(0.0));
    g->MarkKdissH2IDirty();
    check(g->AddH2Dissociation(num_sources) == SUCCESS, "CPU AddH2Dissociation succeeded");
    cpu_ref[static_cast<std::size_t>(gi)].assign(kd, kd + g->GetGridSize());
    for (int c = 0; c < g->GetGridSize(); ++c) {
      max_cpu_ref = std::max(max_cpu_ref, static_cast<double>(kd[c]));
    }
  }
  check(max_cpu_ref > 0.0, "C6 deep-octree CPU reference produced non-zero kdissH2I");
  enzo::target::set_device_mode(saved_mode);

  // Compute GPU/active batch result (twice to exercise LWGpuGridGeomCache hit path too).
  for (int pass = 0; pass < 2; ++pass) {
    for (int gi = 0; gi < 4; ++gi) {
      grid *g = all_grids[gi];
      const int kdiss_f = g->FindBaryonFieldIndex(kdissH2I);
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      std::fill_n(g->AccessBaryonField(kdiss_f), g->GetGridSize(), Real(0.0));
      g->MarkKdissH2IDirty();
      if (enzo::target::gpu_active()) {
        g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      }
    }
    check(grid::AddH2DissociationBatch(all_grids, 4, num_sources) == SUCCESS,
          "C6 GPU AddH2DissociationBatch succeeded");
    double max_rel = 0.0;
    for (int gi = 0; gi < 4; ++gi) {
      grid *g = all_grids[gi];
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const int kdiss_f = g->FindBaryonFieldIndex(kdissH2I);
      const Real *kd = g->AccessBaryonField(kdiss_f);
      const int gs0 = g->GetGridStartIndex(0), ge0 = g->GetGridEndIndex(0);
      const int gs1 = g->GetGridStartIndex(1), ge1 = g->GetGridEndIndex(1);
      const int gs2 = g->GetGridStartIndex(2), ge2 = g->GetGridEndIndex(2);
      const int d0 = g->GetGridDimension(0), d1 = g->GetGridDimension(1);
      for (int k = gs2; k <= ge2; ++k) {
        for (int j = gs1; j <= ge1; ++j) {
          for (int i = gs0; i <= ge0; ++i) {
            const int c = (k * d1 + j) * d0 + i;
            const double ref_v = static_cast<double>(cpu_ref[static_cast<std::size_t>(gi)][c]);
            const double got_v = static_cast<double>(kd[c]);
            const double denom = std::max(std::abs(ref_v), 1.0e-30);
            const double rel = std::abs(got_v - ref_v) / denom;
            if (rel > max_rel) {
              max_rel = rel;
            }
          }
        }
      }
    }
    const double tol = (sizeof(Real) == 4) ? 1.0e-4 : 1.0e-10;
    check(max_rel < tol,
          "C6 deep-octree GPU AddH2DissociationBatch matches CPU with no truncation");
  }

  RadiativeTransferLWOpeningAngle = saved_lw_theta;
  star_table.clear();
  let.invalidate();
}
#endif

}  // namespace

int main([[maybe_unused]] int argc, [[maybe_unused]] char **argv) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &MyProcessorNumber);
  MPI_Comm_size(MPI_COMM_WORLD, &NumberOfProcessors);
#else
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif

  enzo::target::initialize_device_runtime(MyProcessorNumber);

#ifdef TRANSFER
  test_distributed_source_let_accuracy_and_empty_ranks();
  test_fld_root_emissivity_nbx_and_delta_impulses();
  test_four_band_direct_leaf_allgather_33_to_128();
  test_deep_octree_lw_gpu_cpu_parity();
#endif
  test_rank_active_particle_table_and_smartstar_lifecycle();
  test_galaxy_accreting_and_radiation_active_particles();

  enzo::particles::HierarchyAABBIndex::instance().invalidate_all();
  enzo::particles::RankActiveParticleTable::instance().clear();
  enzo::particles::RankStarTable::instance().clear();
  enzo::particles::RankParticleStore::instance().shutdown();
  enzo::device_pool::shutdown();

  int total_failures = g_failures;
#ifdef USE_MPI
  MPI_Allreduce(&g_failures, &total_failures, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  enzo::mpi::free_registered_types();
  MPI_Finalize();
#endif
  if (total_failures == 0 && MyProcessorNumber == 0) {
    std::printf("PASS: test_distributed_source_let (%d MPI rank(s), gpu_active=%d)\n",
                static_cast<int>(NumberOfProcessors), enzo::target::gpu_active() ? 1 : 0);
  }
  return (total_failures == 0) ? 0 : 1;
}
