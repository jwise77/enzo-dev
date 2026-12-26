/***********************************************************************
/
/  GALAXY PARTICLE TYPE
/
/  written by: Stephen Skory
/  date:       August, 2012
/
/  PURPOSE:
/
************************************************************************/

#include "ActiveParticle_GalaxyParticle.h"
#include "EnzoTableBroadcast.h"
#include "LevelHierarchy.h"
#include "EnzoParamIO.h"

namespace {
struct GalaxyCandidateRow {
  Real x = 0.0, y = 0.0, z = 0.0;
  Real vx = 0.0, vy = 0.0, vz = 0.0;
  Real dens = 0.0, radius = 0.0;
};

int g_galaxy_cached_cycle = -1;
std::vector<GalaxyCandidateRow> g_galaxy_candidates;

// Parses whitespace-delimited (x, y, z, vx, vy, vz, dens, radius) rows (code units) from
// in-memory `text` into `out`, clearing `out` first.
void ParseGalaxyCandidates(std::string_view text, std::vector<GalaxyCandidateRow> &out) {
  out.clear();
  enzo::MemoryLineReader reader(text);
  char line[MAX_LINE_LENGTH];
  while (reader.getline(line, MAX_LINE_LENGTH)) {
    GalaxyCandidateRow row;
    enzo::scan_values(line, row.x, row.y, row.z, row.vx, row.vy, row.vz, row.dens, row.radius);
    out.push_back(row);
  }
}
}  // namespace

/* We need to make sure that we can operate on the grid, so this dance is
 * necessary to make sure that grid is 'friend' to this particle type. */

class GalaxyParticleGrid : private grid {
  friend class ActiveParticleType_GalaxyParticle;
};

/* Note that we only refer to GalaxyParticleGrid here. 
 * Given a grid object, we static cast to get this:
 *
 *    GalaxyParticleGrid *thisgrid =
 *      static_cast<GalaxyParticleGrid *>(thisgrid_orig); */

int ActiveParticleType_GalaxyParticle::InitializeParticleType(void) {
  // Need to turn on particle mass flagging if it isn't already turned on.
  ActiveParticleType::EnableParticleMassRefinement();

  /* Add on the Particle Array Handlers */
  typedef ActiveParticleType_GalaxyParticle ap;
  AttributeVector &ah = ap::AttributeHandlers;
  ActiveParticleType::SetupBaseParticleAttributes(ah);

  ah.push_back(new Handler<ap, Real, &ap::Radius>("Radius"));
  ah.push_back(new Handler<ap, int, &ap::initialized>("initialized"));

  return SUCCESS;
}

// Collectively checks and reads `gp{:04d}.txt` on rank 0 once per root-grid cycle via
// MPI_Bcast helpers, caching parsed rows in g_galaxy_candidates for EvaluateFormation.
int ActiveParticleType_GalaxyParticle::LoadCycleFormationTable(int cycle) {
  if (g_galaxy_cached_cycle == cycle) {
    return SUCCESS;
  }
  g_galaxy_cached_cycle = cycle;
  g_galaxy_candidates.clear();

  char fname[32];
  enzo::format_to_buf(fname, "gp{:04d}.txt", cycle);
  if (!enzo::file_exists_rank0_bcast(fname)) {
    return SUCCESS;
  }
  std::string table_text;
  if (enzo::read_text_file_rank0_bcast(fname, table_text)) {
    ParseGalaxyCandidates(table_text, g_galaxy_candidates);
  }
  return SUCCESS;
}

// Inserts zero-mass galaxy active particles from the cached per-cycle `gp{:04d}.txt` table
// (using a local file fallback when invoked standalone outside BeforeEvolveLevel) for each
// candidate inside [GridLeftEdge, GridRightEdge). Mass is populated later in EvaluateFeedback.
// Host-only.
int ActiveParticleType_GalaxyParticle::EvaluateFormation(grid *thisgrid_orig,
                                                         ActiveParticleFormationData &data) {
  // We actually allow insertion where there isn't maximum refinement,
  // although it's probably the case already, because we care about halos
  // not gas properties.
  // Let's read in some galaxy particle data (collectively preloaded once per
  // root-grid cycle in BeforeEvolveLevel; local fallback if called standalone).
  if (g_galaxy_cached_cycle != LevelCycleCount[0]) {
    g_galaxy_cached_cycle = LevelCycleCount[0];
    g_galaxy_candidates.clear();
    char fname[32];
    enzo::format_to_buf(fname, "gp{:04d}.txt", LevelCycleCount[0]);
    std::string table_text;
    if (enzo::read_text_file_local(fname, table_text)) {
      ParseGalaxyCandidates(table_text, g_galaxy_candidates);
    }
  }

  if (g_galaxy_candidates.empty()) {
    return SUCCESS;
  }

  GalaxyParticleGrid *thisGrid = static_cast<GalaxyParticleGrid *>(thisgrid_orig);

  for (const GalaxyCandidateRow &row : g_galaxy_candidates) {
    const Real x = row.x, y = row.y, z = row.z;
    const Real vx = row.vx, vy = row.vy, vz = row.vz;
    const Real dens = row.dens, radius = row.radius;

    // If this particle is outside this grid,
    // we don't do anything.
    if (x < thisGrid->GridLeftEdge[0] || x >= thisGrid->GridRightEdge[0] ||
        y < thisGrid->GridLeftEdge[1] || y >= thisGrid->GridRightEdge[1] ||
        z < thisGrid->GridLeftEdge[2] || z >= thisGrid->GridRightEdge[2]) {
      continue;
    }

    enzo::print(stderr, "{} {} inserting particle {:f} {:f} {:f} {:f} {:f}\n", MyProcessorNumber,
                data.GridID, x, y, z, dens, radius);

    // If no more room for particles, throw an ENZO_FAIL
    if (data.NumberOfNewParticles >= data.MaxNumberOfNewParticles) {
      return FAIL;
    }

    ActiveParticleType_GalaxyParticle *np = new ActiveParticleType_GalaxyParticle();
    data.NumberOfNewParticles++;
    data.NewParticles.insert(*np);

    np->type = np->GetEnabledParticleID();
    np->BirthTime = thisGrid->ReturnTime();

    np->level = data.level;
    np->GridID = data.GridID;
    np->CurrentGrid = thisGrid;

    np->pos[0] = x;
    np->pos[1] = y;
    np->pos[2] = z;

    // This particle is born with zero mass (density), we'll fix this
    // when we apply 'feedback' in EvaluateFeedback.
    np->Mass = 0.;

    np->vel[0] = vx;
    np->vel[1] = vy;
    np->vel[2] = vz;

    np->Radius = radius;
    np->Metallicity = 0.0;
    np->initialized = 0;
  }

  return SUCCESS;
}

void ActiveParticleType_GalaxyParticle::DescribeSupplementalData(
    ActiveParticleFormationDataFlags &flags) {
  flags.DarkMatterDensity = true;
  flags.Temperature = true;
  flags.MetalField = true;
}

// Syncs RankActiveParticleTable and deposits spherical refinement zones using each rank-local
// galaxy particle's Radius (code units) onto `level` via deposit_refinement_zones. Host-only;
// MPI-collective.
int ActiveParticleType_GalaxyParticle::SetFlaggingField(LevelHierarchyEntry *LevelArray[],
                                                        int level, int /*TopGridDims*/[],
                                                        int GalaxyParticleID) {
  auto &ap_table = enzo::particles::RankActiveParticleTable::instance();
  ap_table.sync_from_hierarchy(LevelArray);
  const auto &local_gps = ap_table.entries(GalaxyParticleID);
  std::vector<enzo::particles::APRefinementZonePOD> local_zones;
  local_zones.reserve(local_gps.size());
  for (ActiveParticleType *base_ap : local_gps) {
    if (base_ap == nullptr) {
      continue;
    }
    const FLOAT *p = base_ap->ReturnPosition();
    enzo::particles::APRefinementZonePOD z{};
    z.pos[0] = p[0];
    z.pos[1] = p[1];
    z.pos[2] = p[2];
    z.radius = static_cast<ActiveParticleType_GalaxyParticle *>(base_ap)->Radius;
    local_zones.push_back(z);
  }
  return ap_table.deposit_refinement_zones(LevelArray, level, local_zones);
}

// Collectively gathers all GalaxyParticle instances across MPI ranks into OutList in
// deterministic ascending rank then ascending Identifier order, and rebinds CurrentGrid on
// each entry against LevelArray (GridID match, falling back to PointInGrid). Under serial or
// non-MPI builds, unpacks directly from the local serialized buffer. Host-only.
void ActiveParticleType_GalaxyParticle::GatherGlobalGalaxyParticles(
    LevelHierarchyEntry *LevelArray[], int GalaxyParticleID,
    ActiveParticleList<ActiveParticleType> &OutList) {
  // Step 1: Sync local table, clone rank-local galaxy particles, and pack into loc_buf.
  OutList.clear();
  if (GalaxyParticleID < 0 || GalaxyParticleID >= EnabledActiveParticlesCount ||
      EnabledActiveParticles[GalaxyParticleID] == nullptr) {
    return;
  }
  ActiveParticleType_info *info = EnabledActiveParticles[GalaxyParticleID];

  auto &ap_table = enzo::particles::RankActiveParticleTable::instance();
  ap_table.sync_from_hierarchy(LevelArray);
  const auto &local_gps = ap_table.entries(GalaxyParticleID);

  ActiveParticleList<ActiveParticleType> local_list(static_cast<int>(local_gps.size()));
  for (ActiveParticleType *base_ap : local_gps) {
    if (base_ap != nullptr) {
      local_list.copy_and_insert(*base_ap);
    }
  }
  const int loc_cnt = local_list.size();
  const int loc_bytes = (loc_cnt > 0) ? info->ReturnListBufferSize(local_list, loc_cnt) : 0;
  std::vector<char> loc_buf(static_cast<std::size_t>(std::max(0, loc_bytes)));
  if (loc_cnt > 0 && loc_bytes > 0) {
    info->FillBuffer(local_list, loc_cnt, loc_buf.data());
  }

  // Step 2: Gather serialized payloads across ranks in ascending rank order for determinism.
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    std::vector<int> rcounts(static_cast<std::size_t>(NumberOfProcessors), 0);
    std::vector<int> rbytes(static_cast<std::size_t>(NumberOfProcessors), 0);
    MPI_Allgather(&loc_cnt, 1, MPI_INT, rcounts.data(), 1, MPI_INT, MPI_COMM_WORLD);
    MPI_Allgather(&loc_bytes, 1, MPI_INT, rbytes.data(), 1, MPI_INT, MPI_COMM_WORLD);
    std::vector<int> rdispls(static_cast<std::size_t>(NumberOfProcessors), 0);
    int tot_bytes = 0;
    int tot_cnt = 0;
    for (int r = 0; r < NumberOfProcessors; ++r) {
      rdispls[static_cast<std::size_t>(r)] = tot_bytes;
      tot_bytes += rbytes[static_cast<std::size_t>(r)];
      tot_cnt += rcounts[static_cast<std::size_t>(r)];
    }
    if (tot_cnt > 0 && tot_bytes > 0) {
      std::vector<char> glb_buf(static_cast<std::size_t>(tot_bytes));
      MPI_Allgatherv(loc_bytes > 0 ? loc_buf.data() : nullptr, loc_bytes, enzo::mpi_type<char>(),
                     glb_buf.data(), rbytes.data(), rdispls.data(), enzo::mpi_type<char>(),
                     MPI_COMM_WORLD);
      OutList.reserve(tot_cnt);
      for (int r = 0; r < NumberOfProcessors; ++r) {
        if (rcounts[static_cast<std::size_t>(r)] > 0) {
          info->UnpackBuffer(glb_buf.data() + rdispls[static_cast<std::size_t>(r)], 0, OutList,
                             rcounts[static_cast<std::size_t>(r)]);
        }
      }
    }
  } else
#endif
  {
    if (loc_cnt > 0 && loc_bytes > 0) {
      OutList.reserve(loc_cnt);
      info->UnpackBuffer(loc_buf.data(), 0, OutList, loc_cnt);
    }
  }

  // Step 3: Rebind CurrentGrid pointers on LevelArray (GridID match, PointInGrid fallback).
  for (int i = 0; i < OutList.size(); ++i) {
    auto *gp = static_cast<ActiveParticleType_GalaxyParticle *>(OutList[i]);
    if (gp == nullptr) {
      continue;
    }
    gp->type = GalaxyParticleID;
    const int lvl = gp->ReturnLevel();
    const int gid = gp->ReturnGridID();
    if (LevelArray != nullptr && lvl >= 0 && lvl < MAX_DEPTH_OF_HIERARCHY) {
      grid *matched = nullptr;
      if (gid >= 0) {
        for (LevelHierarchyEntry *cur = LevelArray[lvl]; cur != nullptr;
             cur = cur->NextGridThisLevel) {
          if (cur->GridData != nullptr && cur->GridData->GetGridID() == gid) {
            matched = cur->GridData;
            break;
          }
        }
      }
      if (matched == nullptr) {
        for (LevelHierarchyEntry *cur = LevelArray[lvl]; cur != nullptr;
             cur = cur->NextGridThisLevel) {
          if (cur->GridData != nullptr && cur->GridData->PointInGrid(gp->ReturnPosition())) {
            matched = cur->GridData;
            break;
          }
        }
      }
      if (matched != nullptr) {
        gp->AssignCurrentGrid(matched);
      }
    }
  }
  // Step 4: Sort gathered particles by ascending Identifier for rank-independent order.
  if (OutList.size() > 1) {
    OutList.sort_number(0, OutList.size());
  }
}

grid *ConstructFeedbackZone(ActiveParticleType *ThisParticle, int FeedbackRadius, FLOAT dx,
                            HierarchyEntry **Grids, int NumberOfGrids, int SendField);

int DistributeFeedbackZone(grid *FeedbackZones, HierarchyEntry **Grids, int NumberOfGrids,
                           int SendField);

int ActiveParticleType_GalaxyParticle::SubtractMassFromGrid(
    int nParticles, ActiveParticleList<ActiveParticleType> &ParticleList,
    LevelHierarchyEntry *LevelArray[], FLOAT dx, int ThisLevel) {
  // This function is a work in progress.
  return SUCCESS;

  /* Skip subtraction if we're not on the maximum refinement level. 
     This should only ever happen right after creation and then
     only in pathological cases where sink creation is happening at 
     the edges of two regions at the maximum refinement level.
     At any rate, this means that the subtraction may be delayed by a cycle
     at most.
   */

  //   if (ThisLevel < MaximumRefinementLevel)
  //     return SUCCESS;
  //
  //   /* For each particle, loop over all of the grids and subtract
  //      if the grid overlaps with the accretion zone. */
  //
  //   int i, NumberOfGrids;
  //   int *FeedbackRadius = NULL;
  //   HierarchyEntry **Grids = NULL;
  //   grid *particleGrid = NULL;
  //
  //   bool ParticleIsOnThisProc, ParticleIsOnThisGrid;
  //
  //   float SubtractedMass, SubtractedMomentum[3] = {};
  //
  //   NumberOfGrids = GenerateGridArray(LevelArray, ThisLevel, &Grids);
  //
  //   // FeedbackRadius is different for all galaxy particles, and we need to
  //   // convert it to cells.
  //   FeedbackRadius = new int[nParticles];
  //   for (i = 0; i < nParticles; i++) {
  //     FeedbackRadius[i] = int(static_cast<ActiveParticleType_GalaxyParticle*>(ParticleList[i])->Radius / dx);
  //   }
  //   grid** FeedbackZones = ConstructFeedbackZones(ParticleList, nParticles,
  //     FeedbackRadius, dx, Grids, NumberOfGrids);
  //
  //   for (i = 0; i < nParticles; i++) {
  //     grid* FeedbackZone = FeedbackZones[i];
  //     if (MyProcessorNumber == FeedbackZone->ReturnProcessorNumber()) {
  //
  //
  //       if (FeedbackZone->AccreteOntoAccretingParticle(&ParticleList[i],FeedbackRadius[i]*dx,&AccretionRate) == FAIL)
  // 	return FAIL;
  //
  //       // No need to communicate the accretion rate to the other CPUs since this particle is already local.
  //       static_cast<ActiveParticleType_AccretingParticle*>(ParticleList[i])->AccretionRate = AccretionRate;
  //     }
  //   }
  //
  //   DistributeFeedbackZones(FeedbackZones, nParticles, Grids, NumberOfGrids);
  //
  //   for (i = 0; i < nParticles; i++) {
  //     delete FeedbackZones[i];
  //   }
  //
  //   delete [] FeedbackZones;
  //
  //   if (AssignActiveParticlesToGrids(ParticleList, nParticles, LevelArray) == FAIL)
  //     return FAIL;
  //
  //   delete [] Grids;
  //   return SUCCESS;
}

// Applies galaxy-particle feedback over ALL_FIELDS on MaximumRefinementLevel. For each
// particle, builds a temporary FeedbackZone of integer radius nint(Radius / dx), runs
// ApplyGalaxyParticleFeedback on its owning rank, and distributes updated fields back to
// overlapping grids. Host-only; MPI-collective via Construct/DistributeFeedbackZone.
int ActiveParticleType_GalaxyParticle::GalaxyParticleFeedback(
    int nParticles, ActiveParticleList<ActiveParticleType> &ParticleList, FLOAT dx,
    LevelHierarchyEntry *LevelArray[], int ThisLevel, FLOAT period[MAX_DIMENSION]) {
  /* Skip if we're not on the maximum refinement level. 
     This should only ever happen right after creation and then
     only in pathological cases where creation is happening at 
     the edges of two regions at the maximum refinement level */

  if (ThisLevel < MaximumRefinementLevel)
    return SUCCESS;

  /* For each particle, loop over all of the grids and do feedback 
     if the grid overlaps with the feedback zone                   */

  int i, NumberOfGrids;
  HierarchyEntry **Grids = NULL;

  NumberOfGrids = GenerateGridArray(LevelArray, ThisLevel, &Grids);

  enzo::ScratchScope scratch;
  int *FeedbackRadius = scratch.alloc<int>(static_cast<std::size_t>(nParticles));
  for (i = 0; i < nParticles; i++) {
    FeedbackRadius[i] =
        enzo::nint(static_cast<ActiveParticleType_GalaxyParticle *>(ParticleList[i])->Radius / dx);
  }

  for (i = 0; i < nParticles; i++) {
    grid *FeedbackZone = ConstructFeedbackZone(ParticleList[i], FeedbackRadius[i], dx, Grids,
                                               NumberOfGrids, ALL_FIELDS);

    if (MyProcessorNumber == FeedbackZone->ReturnProcessorNumber()) {
      if (FeedbackZone->ApplyGalaxyParticleFeedback(&ParticleList[i]) == FAIL) {
        delete FeedbackZone;
        delete[] Grids;
        return FAIL;
      }
    }

    DistributeFeedbackZone(FeedbackZone, Grids, NumberOfGrids, ALL_FIELDS);

    delete FeedbackZone;
  }

  delete[] Grids;
  return SUCCESS;
}

// Applies galaxy-particle gravitational mass deposition over GRAVITATING_MASS_FIELD on
// MaximumRefinementLevel using temporary FeedbackZones of integer radius nint(Radius / dx),
// executing ApplyGalaxyParticleGravity on the owning rank and distributing results back to
// overlapping grids. Host-only; MPI-collective via Construct/DistributeFeedbackZone.
int ActiveParticleType_GalaxyParticle::GalaxyParticleGravity(
    int nParticles, ActiveParticleList<ActiveParticleType> &ParticleList, FLOAT dx,
    LevelHierarchyEntry *LevelArray[], int ThisLevel, FLOAT period[MAX_DIMENSION]) {
  /* Skip if we're not on the maximum refinement level. 
     This should only ever happen right after creation and then
     only in pathological cases where creation is happening at 
     the edges of two regions at the maximum refinement level */

  if (ThisLevel < MaximumRefinementLevel)
    return SUCCESS;

  /* For each particle, loop over all of the grids and do gravity 
     if the grid overlaps with the feedback zone                   */

  int i, NumberOfGrids;
  HierarchyEntry **Grids = NULL;

  NumberOfGrids = GenerateGridArray(LevelArray, ThisLevel, &Grids);

  enzo::ScratchScope scratch;
  int *FeedbackRadius = scratch.alloc<int>(static_cast<std::size_t>(nParticles));
  for (i = 0; i < nParticles; i++) {
    FeedbackRadius[i] =
        enzo::nint(static_cast<ActiveParticleType_GalaxyParticle *>(ParticleList[i])->Radius / dx);
  }

  for (i = 0; i < nParticles; i++) {
    grid *FeedbackZone = ConstructFeedbackZone(ParticleList[i], FeedbackRadius[i], dx, Grids,
                                               NumberOfGrids, GRAVITATING_MASS_FIELD);

    if (MyProcessorNumber == FeedbackZone->ReturnProcessorNumber()) {
      if (FeedbackZone->ApplyGalaxyParticleGravity(&ParticleList[i]) == FAIL) {
        delete FeedbackZone;
        delete[] Grids;
        return FAIL;
      }
    }

    DistributeFeedbackZone(FeedbackZone, Grids, NumberOfGrids, GRAVITATING_MASS_FIELD);

    delete FeedbackZone;
  }

  delete[] Grids;
  return SUCCESS;
}

ActiveParticleType_info *RegisterActiveParticle_GalaxyParticle() {
  static ActiveParticleType_info *info =
      register_ptype<ActiveParticleType_GalaxyParticle>("GalaxyParticle");
  return info;
}

std::vector<ParticleAttributeHandler *> ActiveParticleType_GalaxyParticle::AttributeHandlers;
