/***********************************************************************
/
/  COMMUNICATION ROUTINE: SUM PARTICLE MASS FLAGGING FIELD
/
/  written by: John Wise
/  date:       May, 2009
/  modified:   
/
/  PURPOSE:
/
************************************************************************/
#define NO_TIMING

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <algorithm>
#include <cmath>
#include <map>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoLevelPipeline.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "StarParticleData.h"
#include "StarTypeDescriptors.h"
#include "communication.h"
#include "SortCompareFunctions.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiSparseNBX.h"
#include "particles/HierarchyAABBIndex.h"
#include "particles/RankParticleKernels.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarTable.h"
#include "phys_constants.h"
#include "star/IndividualStarParams.h"
#include "star/PopIIINSMPhysics.h"

void my_exit(int status);
double ReturnWallTime(void);
int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);
int CommunicationBufferPurge(void);
std::int32_t compare_proc1(const void *a, const void *b);
std::int32_t compare_grid1(const void *a, const void *b);
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);

namespace {

// Returns true if individual-star (or PopIII NSM) must-refine AMR flagging is enabled at
// `level` for `MustRefineMethod`. Evaluates globally identical simulation parameters across
// all MPI ranks.
bool IsIndividualStarMustRefineActive(int level, int MustRefineMethod) noexcept {
  if (MustRefineMethod == INT_UNDEFINED) {
    return false;
  }
  // Collective gate: globally identical parameter check across all MPI ranks.
  const bool nsm_enabled = (enzo::star::GlobalPopIIINSMParams().enabled != 0);
  if (!(STARMAKE_METHOD(INDIVIDUAL_STAR) || STARFEED_METHOD(INDIVIDUAL_STAR) ||
        (nsm_enabled && STARFEED_METHOD(POP3_STAR)))) {
    return false;
  }
  const auto &params = enzo::star::GlobalIndividualStarParams();
  const int target_level =
      (params.refine_to_level >= 0) ? params.refine_to_level : MustRefineParticlesRefineToLevel;
  return (target_level > 0 && level < target_level && level < MaximumRefinementLevel);
}

// Decides whether an individual star, PopIII star/binary, WD, or neutron-star binary requires
// must-refine AMR coverage at `time_now` [code time]. Returns true when feedback is active,
// ionizing radiation is active above `params.radiation_min_mass` [Msun], or an eligible
// supernova/merger (`mproj` in Msun, `lifetime` in code time) falls within `refine_lead_code`.
bool ShouldMustRefineIndividualStar(int ptype, int feedback_flag, double mproj, Coord birth_time,
                                    Real lifetime, std::int8_t snia_channel, Coord time_now,
                                    double refine_lead_code,
                                    const enzo::star::IndividualStarParams &params,
                                    bool is_pop3_binary = false) noexcept {
  const int abs_t = enzo::abs(ptype);
  const bool is_nsb = (abs_t == PARTICLE_TYPE_NEUTRON_STAR_BINARY);
  if (!enzo::star::IsIndividualStarFamilyType(ptype) && !is_nsb && !is_pop3_binary) {
    return false;
  }
  if (enzo::star::IsMultiElementStarFeedbackFlag(feedback_flag) ||
      (is_pop3_binary && feedback_flag == SUPERNOVA)) {
    return true;
  }
  if (params.refine_for_radiation != 0 &&
      (abs_t == PARTICLE_TYPE_INDIVIDUAL_STAR || abs_t == PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII ||
       is_pop3_binary) &&
      mproj >= static_cast<double>(params.radiation_min_mass) &&
      time_now <= birth_time + static_cast<Coord>(lifetime)) {
    return true;
  }

  // Check supernova/merger mass channels and compare remaining lifetime against lead window.
  bool will_sn = false;
  if (abs_t == PARTICLE_TYPE_INDIVIDUAL_STAR) {
    will_sn = (mproj >= static_cast<double>(params.snii_mass_cutoff) &&
               mproj < static_cast<double>(params.direct_collapse_threshold));
  } else if (abs_t == PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII && PopIIISupernovaExplosions == TRUE) {
    will_sn = ((mproj >= static_cast<double>(params.type2_lower_mass) &&
                mproj <= static_cast<double>(params.type2_upper_mass)) ||
               (mproj >= static_cast<double>(params.pisn_lower_mass) &&
                mproj <= static_cast<double>(params.pisn_upper_mass)));
  } else if (is_pop3_binary) {
    will_sn = enzo::star::WillPopIIIExplode(mproj, PopIIISupernovaExplosions == TRUE);
  } else if (abs_t == PARTICLE_TYPE_INDIVIDUAL_STAR_WD && snia_channel >= 0) {
    will_sn = true;
  } else if (is_nsb) {
    will_sn = true;
  }
  if (!will_sn) {
    return false;
  }
  const double time_to_sn =
      static_cast<double>((birth_time + static_cast<Coord>(lifetime)) - time_now);
  return time_to_sn <= refine_lead_code;
}

/*
 * Collects axis-aligned `kBoxLinf` must-refine zones around qualifying individual stars,
 * PopIII stars/binaries, WDs, and neutron-star binaries owned by this MPI rank on `level`.
 *
 * Step 1: Gate on active must-refine parameters, fetch CGS units at `time_now`, and compute
 *         box half-width [code length] and pre-explosion lead window [code time].
 * Step 2: Define a local emitter wrapping `ShouldMustRefineIndividualStar` into
 *         `RefinementZonePOD` boxes (`kBoxLinf`, `include_ghost_reach = 0U`).
 * Step 3: When `RankStarTable` is initialized, scan host-resident star records and individual
 *         sidecars (including secondary binary progenitor masses and SN Ia channels).
 * Step 4: Before `RankStarTable` discovery (e.g., startup `RebuildHierarchy`), inspect local
 *         grid particle arrays across `level..MAX_DEPTH_OF_HIERARCHY-1` on host.
 *
 * MPI/Residency: Rank-local read-only inspection; outputs are later exchanged globally via
 * `ExchangeAndDepositRefinementZones`.
 */
void CollectLocalIndividualStarRefinementZones(
    LevelHierarchyEntry *LevelArray[], int level, int MustRefineMethod,
    std::vector<enzo::particles::RefinementZonePOD> &local_zones_out) {
  local_zones_out.clear();
  if (LevelArray[level] == NULL || !IsIndividualStarMustRefineActive(level, MustRefineMethod)) {
    return;
  }

  // Step 1: Check activation gate and fetch CGS unit conversion factors at `time_now`.
  const auto &params = enzo::star::GlobalIndividualStarParams();
  const FLOAT time_now = LevelArray[level]->GridData->ReturnTime();
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               time_now) == FAIL) {
    return;
  }

  const Coord level_dx = LevelArray[level]->GridData->GetCellWidthSafe(0);
  if (!(level_dx > static_cast<Coord>(0))) {
    return;
  }
  Coord half_width = static_cast<Coord>(std::max(1, params.refine_buffer_size)) * level_dx;
  if (params.refine_to_physical_radius_pc > static_cast<Real>(0)) {
    const Coord phys_hw =
        static_cast<Coord>(1.0001 * static_cast<double>(params.refine_to_physical_radius_pc) *
                           pc_cm / static_cast<double>(LengthUnits));
    half_width = std::max(level_dx, phys_hw);
  }
  const double refine_lead_code = std::max(
      0.0, static_cast<double>(params.refine_time_myr) * Myr_s / static_cast<double>(TimeUnits));

  // Step 2: Helper emitting `kBoxLinf` refinement boxes for stars passing eligibility checks.
  auto emit_if_needed = [&](int ptype, int feedback_flag, double mproj, Coord birth_time,
                            Real lifetime, std::int8_t snia_channel, const Coord pos[3],
                            bool is_pop3_binary = false) {
    if (!ShouldMustRefineIndividualStar(ptype, feedback_flag, mproj, birth_time, lifetime,
                                        snia_channel, time_now, refine_lead_code, params,
                                        is_pop3_binary)) {
      return;
    }
    enzo::particles::RefinementZonePOD z{};
    z.pos[0] = pos[0];
    z.pos[1] = pos[1];
    z.pos[2] = pos[2];
    z.radius = half_width;
    z.shape = static_cast<std::uint8_t>(enzo::particles::RefinementZoneShape::kBoxLinf);
    z.include_ghost_reach = 0U;
    local_zones_out.push_back(z);
  };

  // Step 3: Read rank-local star records and sidecars once `RankStarTable` is populated.
  const bool nsm_enabled = (enzo::star::GlobalPopIIINSMParams().enabled != 0);
  const auto &table = enzo::particles::RankStarTable::instance();
  if (table.initial_discovery_done()) {
    const auto &recs = table.records();
    for (int i = 0; i < static_cast<int>(recs.size()); ++i) {
      const auto &r = recs[static_cast<std::size_t>(i)];
      const int abs_t = enzo::abs(r.type);
      const auto *sc = table.indiv_sidecar_for_record(i);
      const bool is_pop3_binary =
          nsm_enabled && (abs_t == PARTICLE_TYPE_SINGLE_STAR) && (sc != nullptr) &&
          (sc->binary_stage != 0U || sc->secondary_birth_mass_msun > static_cast<Real>(0));
      double mproj = (sc != nullptr && sc->birth_mass_msun > static_cast<Real>(0))
                         ? static_cast<double>(sc->birth_mass_msun)
                         : static_cast<double>(r.mass_msun);
      if (sc != nullptr &&
          sc->binary_stage ==
              static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kSecondaryAlive) &&
          sc->secondary_birth_mass_msun > static_cast<Real>(0)) {
        mproj = static_cast<double>(sc->secondary_birth_mass_msun);
      }
      const std::int8_t snia_ch = (sc != nullptr) ? sc->snia_channel : static_cast<std::int8_t>(-1);
      emit_if_needed(r.type, r.feedback_flag, mproj, r.birth_time, r.lifetime, snia_ch, r.pos,
                     is_pop3_binary);
    }
    return;
  }

  // Step 4: Pre-RankStarTable initialization (RefineHierarchyAtStart / multi-pass
  // RebuildHierarchy before StarParticleInitialize): inspect local grid particle arrays across
  // level..max_depth so stars already placed on child levels keep parent patches refined.
  auto &store = enzo::particles::RankParticleStore::instance();
  const double mass_units =
      static_cast<double>(DensityUnits) * std::pow(static_cast<double>(LengthUnits), 3.0);
  for (int scan_lvl = level; scan_lvl < MAX_DEPTH_OF_HIERARCHY; ++scan_lvl) {
    if (LevelArray[scan_lvl] == nullptr) {
      continue;
    }
    if (store.is_initialized()) {
      store.require_level_on_host(scan_lvl, enzo::target::AccessMode::kReadOnly);
    }
    for (LevelHierarchyEntry *le = LevelArray[scan_lvl]; le != nullptr;
         le = le->NextGridThisLevel) {
      grid *g = le->GridData;
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      const int npart = g->ReturnNumberOfParticles();
      const int *pt = g->GetParticleTypeHost();
      const Real *pm = g->GetParticleMassHost();
      const FLOAT *px = g->GetParticlePositionHost(0);
      const FLOAT *py = g->GetParticlePositionHost(1);
      const FLOAT *pz = g->GetParticlePositionHost(2);
      const Real *pa0 = (NumberOfParticleAttributes > 0) ? g->GetParticleAttributeHost(0) : nullptr;
      const Real *pa1 = (NumberOfParticleAttributes > 1) ? g->GetParticleAttributeHost(1) : nullptr;
      const Real *pa3 = (NumberOfParticleAttributes > 3) ? g->GetParticleAttributeHost(3) : nullptr;
      if (npart <= 0 || pt == nullptr || px == nullptr) {
        continue;
      }
      const double cell_vol = static_cast<double>(g->GetCellWidthSafe(0)) *
                              static_cast<double>(g->GetCellWidthSafe(1)) *
                              static_cast<double>(g->GetCellWidthSafe(2));
      // Loop over local particles; use `pa3` birth mass [Msun] or fall back to cell-scaled mass.
      for (int p = 0; p < npart; ++p) {
        if (!enzo::star::IsIndividualStarFamilyType(pt[p]) &&
            enzo::abs(pt[p]) != PARTICLE_TYPE_NEUTRON_STAR_BINARY) {
          continue;
        }
        double mproj =
            (pa3 != nullptr && pa3[p] > static_cast<Real>(0)) ? static_cast<double>(pa3[p]) : 0.0;
        if (!(mproj > 0.0) && pm != nullptr) {
          mproj = (static_cast<double>(pm[p]) * cell_vol * mass_units) / SolarMass;
        }
        const Coord btime = (pa0 != nullptr) ? static_cast<Coord>(pa0[p]) : time_now;
        const Real ltime = (pa1 != nullptr) ? pa1[p] : static_cast<Real>(0);
        const Coord ppos[3] = {
            px[p],
            (py != nullptr) ? py[p] : static_cast<Coord>(0),
            (pz != nullptr) ? pz[p] : static_cast<Coord>(0),
        };
        emit_if_needed(pt[p], NO_FEEDBACK, mproj, btime, ltime, -1, ppos);
      }
    }
  }
}

}  // namespace

/*
 * Populates each grid's `ParticleMassFlaggingField` (and must-refine zones) on `level` when
 * `CellFlaggingMethod` enables particle mass (4) or must-refine (8) flagging.
 *
 * Step 1: Early-exit if `level` is empty or at `MaximumRefinementLevel`, collect local
 *         individual-star must-refine zones, and dispatch to the rank-particle flagging fast
 *         path (`DepositRankParticleFlaggingLevel`) when active.
 * Step 2: On legacy grids in serial/`AllLocal` mode, partition grids into heavy (inner OpenMP
 *         threads) and light (outer OpenMP threads) buckets to deposit flagging fields.
 * Step 3: In distributed MPI mode, discover remote-to-local overlap via `SparseExchangeNBXCollect`
 *         and post non-blocking receives (`COMMUNICATION_POST_RECEIVE`) per receiving grid.
 * Step 4: Issue remote sends serially, evaluate local grids in parallel under OpenMP, finish
 *         receives via `CommunicationReceiveHandler`, and exchange individual-star zones.
 *
 * MPI/OpenMP: Collective across all MPI ranks on `level`; restores `CommunicationDirection` to
 * `COMMUNICATION_SEND_RECEIVE` before returning.
 */
int DepositParticleMassFlaggingField(LevelHierarchyEntry *LevelArray[], int level, bool AllLocal) {
  /* Check if there are any grids on this level, and if we're already
     at the maximum refinement level. */

  if (LevelArray[level] == NULL)
    return SUCCESS;

  if (level >= MaximumRefinementLevel)
    return SUCCESS;

  /* Check if there's we're refining by particle mass or must-refine
     particles. */

  int method, ParticleMassMethod = INT_UNDEFINED, MustRefineMethod = INT_UNDEFINED;
  bool ParticleFlaggingOn = false;

  for (method = 0; method < MAX_FLAGGING_METHODS; method++) {
    ParticleFlaggingOn |= (CellFlaggingMethod[method] == 4 || CellFlaggingMethod[method] == 8);
    if (CellFlaggingMethod[method] == 4)
      ParticleMassMethod = method;
    if (CellFlaggingMethod[method] == 8)
      MustRefineMethod = method;
  }

  if (!ParticleFlaggingOn) {
    //fprintf(stdout, "DepositParticleMassFlaggingField not needed!\n");
    return SUCCESS;
  }

  // Step 1: Collect individual-star zones and take rank-particle fast path if enabled.
  const bool all_local_eff = (AllLocal || NumberOfProcessors == 1);
  std::vector<enzo::particles::RefinementZonePOD> indiv_zones;
  CollectLocalIndividualStarRefinementZones(LevelArray, level, MustRefineMethod, indiv_zones);

  if (enzo::particles::DepositRankParticleFlaggingLevel(LevelArray, level, ParticleMassMethod,
                                                        MustRefineMethod, all_local_eff)) {
    if (!IsIndividualStarMustRefineActive(level, MustRefineMethod)) {
      return SUCCESS;
    }
    return enzo::particles::ExchangeAndDepositRefinementZones(
        LevelArray, level, indiv_zones, enzo::mpi::Tag::kIndivStarMustRefineNbx, ParticleMassMethod,
        MustRefineMethod, /*additive=*/false, /*allocate_pmff_if_missing=*/true);
  }

  LevelHierarchyEntry *Temp;

  if (NumberOfProcessors == 1 || AllLocal) {
    // Step 2: Serial/AllLocal path partitioning grids by particle count for nested OpenMP.
    CommunicationDirection = COMMUNICATION_SEND;
    std::vector<grid *> local_grids;
    for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel) {
      if (MyProcessorNumber == Temp->GridData->ReturnProcessorNumber())
        local_grids.push_back(Temp->GridData);
    }
    const int nloc = static_cast<int>(local_grids.size());
    const int max_t = static_cast<int>(enzo_omp::max_threads());
    int total_p = 0;
    for (int gi = 0; gi < nloc; gi++)
      total_p += local_grids[gi]->ReturnNumberOfParticles();
    std::vector<grid *> heavy_grids;
    std::vector<grid *> light_grids;
    heavy_grids.reserve(nloc);
    light_grids.reserve(nloc);
    for (int gi = 0; gi < nloc; gi++) {
      const int np = local_grids[gi]->ReturnNumberOfParticles();
      if (max_t > 1 && (nloc == 1 || (np >= 4096 && np * 2 >= total_p))) {
        heavy_grids.push_back(local_grids[gi]);
      } else {
        light_grids.push_back(local_grids[gi]);
      }
    }
    // Run large grids sequentially with inner OpenMP parallelism, then batch remaining grids.
    int failed = FALSE;
    if (!heavy_grids.empty()) {
      enzo_omp::ScopedNestedGuard heavy_guard(1, max_t);
      for (grid *g : heavy_grids) {
        if (g->SetParticleMassFlaggingField(level, ParticleMassMethod, MustRefineMethod) == FAIL) {
          failed = TRUE;
        }
      }
    }
    if (!light_grids.empty() && !failed) {
      const int nlight = static_cast<int>(light_grids.size());
      const int light_outer = (nlight < max_t) ? nlight : max_t;
      enzo_omp::ScopedNestedGuard light_guard(light_outer, 1);
      enzo_omp::ParallelExceptionGuard light_exc;
#ifdef _OPENMP
#pragma omp parallel for if (light_outer > 1) schedule(dynamic, 1)
#endif
      for (int gi = 0; gi < nlight; gi++) {
        if (light_exc.run([&]() {
              return light_grids[gi]->SetParticleMassFlaggingField(level, ParticleMassMethod,
                                                                   MustRefineMethod);
            }) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
          failed = TRUE;
        }
      }
      if (light_exc.check_or_rethrow() == FAIL) {
        failed = TRUE;
      }
    }
    if (failed) {
      ENZO_FAIL("Error in grid->SetParticleMassFlaggingField(send).\n");
    }

    CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

  }  // ENDIF serial

  else {
#ifdef USE_MPI

    // Step 3: MPI path discovering remote senders with NBX and posting grid receives.
    HierarchyEntry **Grids;
    int i, proc, grid1, NumberOfGrids;
    int TotalNumberOfRecv;
#ifdef TIMING
    int TotalNumberOfSends = 0;
#endif
    two_int *SendList = NULL;
    two_int *SharedList = NULL;

    /* Make a grid array */

    NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);

    /* Determine which processors will be sending flagging fields to
       this processor, bucketed per destination rank for MPI-3 NBX. */

    std::map<int, std::vector<two_int>> peer_sends;
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      proc = Grids[grid1]->GridData->ReturnProcessorNumber();
      if (Grids[grid1]->GridData->ReturnNumberOfParticles() > 0 && proc != MyProcessorNumber) {
        // Destination processor needs the sending processor number.
        peer_sends[proc].push_back({grid1, MyProcessorNumber});
#ifdef TIMING
        TotalNumberOfSends++;
#endif
      }
    }

#ifdef TIMING
    double t0 = ReturnWallTime();
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("--> DPMFF: Before NBX, TotalNumberOfSends = {}\n", TotalNumberOfSends);
#endif

    std::vector<two_int> recv_vec;
    enzo::mpi::SparseExchangeNBXCollect<two_int>(peer_sends, enzo::mpi::Tag::kDepositPmFlagNbx,
                                                 MPI_COMM_WORLD, recv_vec);

    TotalNumberOfRecv = static_cast<int>(recv_vec.size());
    SharedList = new two_int[TotalNumberOfRecv];
    if (TotalNumberOfRecv > 0) {
      std::copy(recv_vec.begin(), recv_vec.end(), SharedList);
    }

#ifdef TIMING
    double t1 = ReturnWallTime();
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("--> DPMFF: After NBX, TotalNumberOfRecv = {} :: {:g} seconds\n",
                  TotalNumberOfRecv, t1 - t0);
#endif

    std::sort(SharedList, SharedList + TotalNumberOfRecv, cmp_grid1());

    int *SendProcs;
    int nSends;
    int count = 0;

#ifdef TIMING
    tt0 = ReturnWallTime();
#endif

    /* Post receives across all grids in one pass */

    CommunicationReceiveIndex = 0;
    CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
    CommunicationDirection = COMMUNICATION_POST_RECEIVE;

    if (TotalNumberOfRecv > 0) {
      for (grid1 = 0; grid1 < NumberOfGrids && count < TotalNumberOfRecv; grid1++) {
        nSends = 0;
        while (SharedList[count].grid <= grid1) {
          count++;
          nSends++;
          if (count == TotalNumberOfRecv)
            break;
        }

        if (nSends > 0) {
          SendProcs = new int[nSends];
          for (i = 0; i < nSends; i++)
            SendProcs[i] = SharedList[count - i - 1].proc;
          if (Grids[grid1]->GridData->SetParticleMassFlaggingField(
                  level, ParticleMassMethod, MustRefineMethod, SendProcs, nSends) == FAIL) {
            ENZO_FAIL("Error in grid->SetParticleMassFlaggingField(receive).\n");
          }
          delete[] SendProcs;
        }  // ENDIF nSends > 0
      }  // ENDFOR grids
    }  // ENDIF TotalNumberOfRecv > 0

    // Step 4: Issue remote MPI sends on master thread, process local grids concurrently
    // with OpenMP, and complete receives.

    CommunicationDirection = COMMUNICATION_SEND;
    std::vector<int> local_pmf_grids;
    local_pmf_grids.reserve(NumberOfGrids);
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        local_pmf_grids.push_back(grid1);
      } else {
        if (Grids[grid1]->GridData->SetParticleMassFlaggingField(level, ParticleMassMethod,
                                                                 MustRefineMethod) == FAIL) {
          ENZO_FAIL("Error in grid->SetParticleMassFlaggingField(send).\n");
        }
      }
    }
    const int nloc_pmf = static_cast<int>(local_pmf_grids.size());
    int pmf_failed = FALSE;
    enzo_omp::ParallelExceptionGuard pmf_exc;
#ifdef _OPENMP
#pragma omp parallel for if (nloc_pmf > 1) schedule(dynamic, 1)
#endif
    for (int idx = 0; idx < nloc_pmf; idx++) {
      if (pmf_exc.run([&]() {
            return Grids[local_pmf_grids[idx]]->GridData->SetParticleMassFlaggingField(
                level, ParticleMassMethod, MustRefineMethod);
          }) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
        pmf_failed = TRUE;
      }
    }
    if (pmf_exc.check_or_rethrow() == FAIL || pmf_failed) {
      ENZO_FAIL("Error in grid->SetParticleMassFlaggingField(local send).\n");
    }

    /* Wait for the receives and sum field */

    if (CommunicationReceiveHandler() == FAIL)
      ENZO_FAIL("CommunicationReceiveHandler() failed!\n");

#ifdef TIMING
    tt1 = ReturnWallTime();
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("DPMFlag: Finished comm. pass over {} grids in {:g} seconds.\n", NumberOfGrids,
                  tt1 - tt0);
#endif

    CommunicationBufferPurge();

    // Set communication direction back to its default
    CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

    delete[] SendList;
    delete[] SharedList;
    delete[] Grids;

#endif /* USE_MPI */

  }  // ENDELSE serial

  return enzo::particles::ExchangeAndDepositRefinementZones(
      LevelArray, level, indiv_zones, enzo::mpi::Tag::kIndivStarMustRefineNbx, ParticleMassMethod,
      MustRefineMethod, /*additive=*/false, /*allocate_pmff_if_missing=*/true);
}

/***********************************************************************/

// Three-way qsort comparator ordering `two_int` pairs by ascending `.grid` index.
std::int32_t compare_grid1(const void *a, const void *b) {
  struct two_int *ia = (struct two_int *)a;
  struct two_int *ib = (struct two_int *)b;
  if (ia->grid - ib->grid < 0)
    return -1;
  else if (ia->grid - ib->grid > 0)
    return 1;
  return 0;
}
/***********************************************************************/

// Three-way qsort comparator ordering `two_int` pairs by ascending `.proc` rank.
std::int32_t compare_proc1(const void *a, const void *b) {
  struct two_int *ia = (struct two_int *)a;
  struct two_int *ib = (struct two_int *)b;
  if (ia->proc - ib->proc < 0)
    return -1;
  else if (ia->proc - ib->proc > 0)

    return 1;
  return 0;
}
