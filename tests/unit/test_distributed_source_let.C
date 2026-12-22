/***********************************************************************
/
/  UNIT & MULTI-RANK MPI TEST: DistributedSourceLET, Rank-Local FLD, &
/                              RankActiveParticleTable / SmartStar
/
/  PURPOSE:
/    Verifies PR 10E across 1, 2, and 4 MPI ranks (CPU & OpenMP GPU offload):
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
#include "ActiveParticle_SmartStar.h"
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

    const double h2_sigma = 3.71e-18 * GlobalTimeUnits / (GlobalLengthUnits * GlobalLengthUnits);
    const double dil_r = 4.848e-6 * enzo::phys::pc_cm / GlobalLengthUnits;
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

    star_table.clear();
    let.invalidate();
  }

  // Verify ActiveParticle multi-band IR + LW source in GlobalRadiationSources propagates across
  // MPI ranks via DistributedSourceLET into kdissH2I, kphHM, and kdissH2II!
  {
    FourRootHierarchy h;
    h.build(/*with_subgrid=*/false, /*with_rt_fields=*/true);
    RadiativeTransfer = TRUE;
    RadiativeTransferOpticallyThinH2 = TRUE;
    RadiativeTransferPeriodicBoundary = TRUE;
    RadiativeTransferH2IIDiss = TRUE;
    RadiativeTransferLWOpeningAngle = Real(0.0);
    PhotonTime = Coord(0.5);

    DeleteGlobalRadiationSources();
    GlobalRadiationSources = new RadiationSourceEntry();
    GlobalRadiationSources->NextSource = nullptr;
    GlobalRadiationSources->PreviousSource = nullptr;

    // Only Rank 0 inserts an ActiveParticle IR+LW source; all ranks must receive kphHM & kdissH2II!
    if (MyProcessorNumber == 0) {
      auto *rs = new RadiationSourceEntry();
      rs->PreviousSource = GlobalRadiationSources;
      rs->NextSource = nullptr;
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
      rs->SED = new Real[2]{Real(0.6), Real(0.4)};
      rs->Position = new Coord[3]{Coord(0.25), Coord(0.25), Coord(0.25)};
      rs->Orientation = nullptr;
      rs->AddedEmissivity = false;
      rs->IsActiveParticle = true;
      GlobalRadiationSources->NextSource = rs;
    }

    grid *all_grids[4] = {h.root_entries[0]->GridData, h.root_entries[1]->GridData,
                          h.root_entries[2]->GridData, h.root_entries[3]->GridData};
    auto &let = enzo::rt::DistributedSourceLET::instance();
    let.invalidate();
    let.ensure_built(all_grids, 4, PhotonTime, Real(0.0), /*collective_exchange=*/true);
    check(let.has_ir_or_h2ii(), "LET detected multi-band IR/H2II ActiveParticle source globally");
    check(grid::AddH2DissociationBatch(all_grids, 4, 1) == SUCCESS,
          "Multi-band IR+LW AddH2DissociationBatch succeeded");

    for (int gi = 0; gi < 4; ++gi) {
      grid *g = all_grids[gi];
      if (g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      const int f_lw = g->FindBaryonFieldIndex(kdissH2I);
      const int f_hm = g->FindBaryonFieldIndex(kphHM);
      const int f_h2ii = g->FindBaryonFieldIndex(kdissH2II);
      const int mid = g->GetIndex(g->GetGridStartIndex(0) + 2, g->GetGridStartIndex(1) + 2,
                                  g->GetGridStartIndex(2) + 2);
      check(g->AccessBaryonField(f_lw)[mid] > Real(0.0) &&
                g->AccessBaryonField(f_hm)[mid] > Real(0.0) &&
                g->AccessBaryonField(f_h2ii)[mid] > Real(0.0),
            "Every rank's local grids received positive kdissH2I, kphHM, and kdissH2II");
    }

    DeleteGlobalRadiationSources();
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
  if (root0->ReturnProcessorNumber() == MyProcessorNumber) {
    const int eta_f = root0->FindBaryonFieldIndex(Emissivity0);
    check(eta_f >= 0, "Root grid 0 has Emissivity0");
    double eta_sum = 0.0;
    for (int c = 0; c < root0->GetGridSize(); ++c) {
      eta_sum += static_cast<double>(root0->AccessBaryonField(eta_f)[c]);
    }
    check(eta_sum > 0.0,
          "Cross-rank subgrid star deposited positive LW Emissivity0 onto Root Grid 0");
  }

  // Test delta-only FLDCorrectForImpulses on kdissH2I:
  PhotonTime = time_fld;
  check(FLDCorrectForImpulses(kdissH2I, h.levels, 0, time_fld, dt_fld) == SUCCESS,
        "FLDCorrectForImpulses first pass succeeded");

  if (sub_g->ReturnProcessorNumber() == MyProcessorNumber) {
    const int idx = star_table.find_index_by_id(PINT(3001));
    check(idx >= 0 && star_table.records()[static_cast<std::size_t>(idx)].added_emissivity != 0,
          "FLDCorrectForImpulses marked RankStarTable::added_emissivity = 1");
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

  RadiativeTransferFLD = 0;
  star_table.clear();
  store.shutdown();
}
#endif  // TRANSFER

void test_rank_active_particle_table_and_smartstar_lifecycle() {
  FourRootHierarchy h;
  h.build(/*with_subgrid=*/false, /*with_rt_fields=*/false);

  static ActiveParticleType_info *s_smartstar_info = nullptr;
  SmartStarSpin = static_cast<Real>(0.674351);
  PopIIIInitialMassFunction = 0;
  PopIIISupernovaRadius = static_cast<Real>(10.0);
  if (s_smartstar_info == nullptr) {
    char ss_name[] = "SmartStar";
    EnableActiveParticleType(ss_name);
    s_smartstar_info = EnabledActiveParticles[0];
  } else {
    EnabledActiveParticles[0] = s_smartstar_info;
    EnabledActiveParticlesCount = 1;
  }
  const int ss_type_id = s_smartstar_info->GetEnabledParticleID();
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
            static_cast<std::uint8_t>(enzo::particles::ParticleDeletionReason::kMergedSink)) {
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
#endif
  test_rank_active_particle_table_and_smartstar_lifecycle();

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
