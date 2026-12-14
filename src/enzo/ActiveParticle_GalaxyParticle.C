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

namespace {
struct GalaxyCandidateRow {
  Real x = 0.0, y = 0.0, z = 0.0;
  Real vx = 0.0, vy = 0.0, vz = 0.0;
  Real dens = 0.0, radius = 0.0;
};

Eint g_galaxy_cached_cycle = -1;
std::vector<GalaxyCandidateRow> g_galaxy_candidates;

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

Eint ActiveParticleType_GalaxyParticle::InitializeParticleType(void) {
  // Need to turn on particle mass flagging if it isn't already turned on.

  bool TurnOnParticleMassRefinement = true;
  Eint method;
  for (method = 0; method < MAX_FLAGGING_METHODS; method++)
    if (CellFlaggingMethod[method] == 8 || CellFlaggingMethod[method] == 4) {
      TurnOnParticleMassRefinement = false;
      break;
    }

  if (TurnOnParticleMassRefinement) {
    method = 0;
    while (CellFlaggingMethod[method] != INT_UNDEFINED)
      method++;
    CellFlaggingMethod[method] = 4;
  }

  /* Add on the Particle Array Handlers */
  typedef ActiveParticleType_GalaxyParticle ap;
  AttributeVector &ah = ap::AttributeHandlers;
  ActiveParticleType::SetupBaseParticleAttributes(ah);

  ah.push_back(new Handler<ap, Real, &ap::Radius>("Radius"));
  ah.push_back(new Handler<ap, Eint, &ap::initialized>("initialized"));

  return SUCCESS;
}

Eint ActiveParticleType_GalaxyParticle::LoadCycleFormationTable(Eint cycle) {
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

Eint ActiveParticleType_GalaxyParticle::EvaluateFormation(grid *thisgrid_orig,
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

Eint ActiveParticleType_GalaxyParticle::EvaluateFeedback(grid *thisgrid_orig,
                                                         ActiveParticleFormationData &data) {
  // Feedback takes place in grid::ApplyGalaxyParticleFeedback.

  return SUCCESS;
}

void ActiveParticleType_GalaxyParticle::DescribeSupplementalData(
    ActiveParticleFormationDataFlags &flags) {
  flags.DarkMatterDensity = true;
  flags.Temperature = true;
  flags.MetalField = true;
}

Eint ActiveParticleType_GalaxyParticle::SetFlaggingField(LevelHierarchyEntry *LevelArray[],
                                                         Eint level, Eint TopGridDims[],
                                                         Eint GalaxyParticleID) {
  /* Generate a list of all galaxy particles in the simulation box */
  Eint i, nParticles;
  FLOAT *pos = NULL, rad;
  ActiveParticleList<ActiveParticleType> GalaxyParticleList;
  LevelHierarchyEntry *Temp = NULL;

  ActiveParticleFindAll(LevelArray, &nParticles, GalaxyParticleID, GalaxyParticleList);

  /* Calculate CellWidth on maximum refinement level */

  // this will fail for noncubic boxes or simulations with MinimimMassForRefinementLevelExponent

  for (i = 0; i < nParticles; i++) {
    pos = GalaxyParticleList[i]->ReturnPosition();
    rad = static_cast<ActiveParticleType_GalaxyParticle *>(GalaxyParticleList[i])->Radius;
    for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel)
      if (Temp->GridData->DepositRefinementZone(level, pos, rad) == FAIL) {
        ENZO_FAIL("Error in grid->DepositRefinementZone.\n")
      }
  }

  return SUCCESS;
}

grid *ConstructFeedbackZone(ActiveParticleType *ThisParticle, Eint FeedbackRadius, FLOAT dx,
                            HierarchyEntry **Grids, Eint NumberOfGrids, Eint SendField);

Eint DistributeFeedbackZone(grid *FeedbackZones, HierarchyEntry **Grids, Eint NumberOfGrids,
                            Eint SendField);

Eint ActiveParticleType_GalaxyParticle::SubtractMassFromGrid(
    Eint nParticles, ActiveParticleList<ActiveParticleType> &ParticleList,
    LevelHierarchyEntry *LevelArray[], FLOAT dx, Eint ThisLevel) {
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

Eint ActiveParticleType_GalaxyParticle::GalaxyParticleFeedback(
    Eint nParticles, ActiveParticleList<ActiveParticleType> &ParticleList, FLOAT dx,
    LevelHierarchyEntry *LevelArray[], Eint ThisLevel, FLOAT period[MAX_DIMENSION]) {
  /* Skip if we're not on the maximum refinement level. 
     This should only ever happen right after creation and then
     only in pathological cases where creation is happening at 
     the edges of two regions at the maximum refinement level */

  if (ThisLevel < MaximumRefinementLevel)
    return SUCCESS;

  /* For each particle, loop over all of the grids and do feedback 
     if the grid overlaps with the feedback zone                   */

  Eint i, NumberOfGrids;
  Eint *FeedbackRadius = NULL;
  HierarchyEntry **Grids = NULL;

  NumberOfGrids = GenerateGridArray(LevelArray, ThisLevel, &Grids);

  FeedbackRadius = new Eint[nParticles];
  for (i = 0; i < nParticles; i++) {
    FeedbackRadius[i] =
        enzo::nint(static_cast<ActiveParticleType_GalaxyParticle *>(ParticleList[i])->Radius / dx);
  }

  for (i = 0; i < nParticles; i++) {
    grid *FeedbackZone = ConstructFeedbackZone(ParticleList[i], FeedbackRadius[i], dx, Grids,
                                               NumberOfGrids, ALL_FIELDS);

    if (MyProcessorNumber == FeedbackZone->ReturnProcessorNumber()) {
      if (FeedbackZone->ApplyGalaxyParticleFeedback(&ParticleList[i]) == FAIL)
        return FAIL;
    }

    DistributeFeedbackZone(FeedbackZone, Grids, NumberOfGrids, ALL_FIELDS);

    delete FeedbackZone;
  }

  delete[] FeedbackRadius;

  if (AssignActiveParticlesToGrids(ParticleList, nParticles, LevelArray) == FAIL)
    return FAIL;

  delete[] Grids;
  return SUCCESS;
}

Eint ActiveParticleType_GalaxyParticle::GalaxyParticleGravity(
    Eint nParticles, ActiveParticleList<ActiveParticleType> &ParticleList, FLOAT dx,
    LevelHierarchyEntry *LevelArray[], Eint ThisLevel, FLOAT period[MAX_DIMENSION]) {
  /* Skip if we're not on the maximum refinement level. 
     This should only ever happen right after creation and then
     only in pathological cases where creation is happening at 
     the edges of two regions at the maximum refinement level */

  if (ThisLevel < MaximumRefinementLevel)
    return SUCCESS;

  /* For each particle, loop over all of the grids and do gravity 
     if the grid overlaps with the feedback zone                   */

  Eint i, NumberOfGrids;
  Eint *FeedbackRadius = NULL;
  HierarchyEntry **Grids = NULL;

  NumberOfGrids = GenerateGridArray(LevelArray, ThisLevel, &Grids);

  FeedbackRadius = new Eint[nParticles];
  for (i = 0; i < nParticles; i++) {
    FeedbackRadius[i] =
        enzo::nint(static_cast<ActiveParticleType_GalaxyParticle *>(ParticleList[i])->Radius / dx);
  }

  for (i = 0; i < nParticles; i++) {
    grid *FeedbackZone = ConstructFeedbackZone(ParticleList[i], FeedbackRadius[i], dx, Grids,
                                               NumberOfGrids, GRAVITATING_MASS_FIELD);

    if (MyProcessorNumber == FeedbackZone->ReturnProcessorNumber()) {
      if (FeedbackZone->ApplyGalaxyParticleGravity(&ParticleList[i]) == FAIL)
        return FAIL;
    }

    DistributeFeedbackZone(FeedbackZone, Grids, NumberOfGrids, GRAVITATING_MASS_FIELD);

    delete FeedbackZone;
  }

  delete[] FeedbackRadius;

  delete[] Grids;
  return SUCCESS;
}

/* 
 * This function can be used to reset the particle acceleration if required.
 * For example if a massless particle needs to be fixed in space. 
 * See ActiveParticle_RadiationParticle.C for details. 
 */
Eint ActiveParticleType_GalaxyParticle::ResetAcceleration(Real *ActiveParticleAcceleration) {
  return SUCCESS;
}

/*
 * For brute force creation of a particle. Useful for converting from 
 * star objects to active particles.
 */
Eint ActiveParticleType_GalaxyParticle::CreateParticle(grid *thisgrid_orig,
                                                       ActiveParticleFormationData &supp_data,
                                                       Eint particle_index) {
  return SUCCESS;
}

ActiveParticleType_info *RegisterActiveParticle_GalaxyParticle() {
  static ActiveParticleType_info *info =
      register_ptype<ActiveParticleType_GalaxyParticle>("GalaxyParticle");
  return info;
}

std::vector<ParticleAttributeHandler *> ActiveParticleType_GalaxyParticle::AttributeHandlers;
