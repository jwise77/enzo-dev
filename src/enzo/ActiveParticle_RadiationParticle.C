/***********************************************************************

  

  written by: John Regan
  date:       March, 2014
  modified1: John Regan - ported to Enzo-3.0

  PURPOSE: Somewhat idealised treatment of radiation sources. 
           This routine creates massless radiation sources 
           at predefined points in the simulation. The sources
           emit radiation for a user defined time. 
          
 
  RETURNS:
     SUCCESS if the particle is successfully created.
     FAIL otherwise
***********************************************************************/

#include "ActiveParticle_RadiationParticle.h"
#include "EnzoTableBroadcast.h"
#include "phys_constants.h"
#include "CosmologyParameters.h"
#include "LevelHierarchy.h"
#include "RadiationSource.h"
#include "EnzoParamIO.h"

#define APDEBUG 0
#define NUMPARAMS 5
#define RadiationSourceLifeTime 1e10  //i.e. infinite

/* We need to make sure that we can operate on the grid, so this dance is
 * necessary to make sure that grid is 'friend' to this particle type. */

class RadiationParticleGrid : private grid {
  friend class ActiveParticleType_RadiationParticle;
};

//Initialize static variables
int ActiveParticleType_RadiationParticle::RadiationNumSources = INT_UNDEFINED;
InitData *ActiveParticleType_RadiationParticle::Root = NULL;
int ActiveParticleType_RadiationParticle::RadiationSEDNumberOfBins = INT_UNDEFINED;
Real *ActiveParticleType_RadiationParticle::RadiationEnergyBins = NULL;
Real *ActiveParticleType_RadiationParticle::RadiationSED = NULL;
Real ActiveParticleType_RadiationParticle::RadiationLifetime = FLOAT_UNDEFINED;
double ActiveParticleType_RadiationParticle::RadiationPhotonsPerSecond = FLOAT_UNDEFINED;
bool ActiveParticleType_RadiationParticle::FixedInSpace = TRUE;
//Redshift
Real CR = 0.0;

// Copies global radiation-source parameters and SED bin tables into static class storage,
// forces FixedInSpace = TRUE, validates RadiativeTransfer is enabled, loads source
// positions and active redshifts via ReadRadiationParameterFile(), and registers base
// active-particle attribute handlers. Collective across MPI ranks during initialization
// because ReadRadiationParameterFile() broadcasts the table from ROOT_PROCESSOR.
int ActiveParticleType_RadiationParticle::InitializeParticleType() {
  RadiationNumSources = NumberOfRadiationParticles;
  RadiationSEDNumberOfBins = NumberOfEnergyBins;
  RadiationEnergyBins = new Real[RadiationSEDNumberOfBins];
  RadiationSED = new Real[RadiationSEDNumberOfBins];
  for (int i = 0; i < RadiationSEDNumberOfBins; i++) {
    RadiationEnergyBins[i] = RadiationEnergyInBin[i];
    RadiationSED[i] = RadiationBinSED[i];
  }
  // Example of what values may look like
  // RadiationEnergyBins[1] = 25.0;
  // RadiationSED[1] = 100.0/RadiationSEDNumberOfBins;
  // RadiationEnergyBins[2] = 55.0;
  // RadiationSED[2] = 100.0/RadiationSEDNumberOfBins;
  // RadiationEnergyBins[3] = 12.8;
  // RadiationSED[3] = 100.0/RadiationSEDNumberOfBins;
  // RadiationEnergyBins[4] = 1;
  // RadiationSED[4] = 100.0/RadiationSEDNumberOfBins;
  // RadiationEnergyBins[5] = 200.0;
  // RadiationSED[5] = 100.0/RadiationSEDNumberOfBins;
  RadiationLifetime = RadiationSourceLifeTime;
  RadiationPhotonsPerSecond = PhotonsPerSecond;
  FixedInSpace = TRUE;  //Hardcoded for the moment but could potentially be a parameter

  /* Error check parameters */

  if (RadiativeTransfer == FALSE)
    ENZO_FAIL("RadiativeTransfer must be turned on with RadiationParticle.");

  enzo::print(stdout, "{}: Initialize RadiationParticle\n", __FUNCTION__);
  if (SUCCESS != ReadRadiationParameterFile()) {
    enzo::print(stderr, "ERROR: Failure to read Radiation Source File.\n");
    ENZO_FAIL("Failure in ActiveParticle_RadiationParticle.\n");
  }

  /* Add on the Particle Array Handlers */
  typedef ActiveParticleType_RadiationParticle ap;
  /* AttributeVector is a vector of ParticleAttributeHandler */
  AttributeVector &ah = ap::AttributeHandlers;
  /* Create the vector ah and populate with the basic members*/
  ActiveParticleType::SetupBaseParticleAttributes(ah);
  return SUCCESS;
}

// Updates Root linked-list Create/Deleteme flags from the current redshift at Time and,
// when TRANSFER is compiled and CallEvolvePhotons is true, registers active local
// radiation particles with the global radiation source list.
//
// Units: LConv = TimeUnits / LengthUnits^3 converts RadiationPhotonsPerSecond (#/s) to
// Enzo's RadiationSourceEntry::Luminosity units ([# / s] * TimeUnits / LengthUnits^3);
// updates module-local redshift cache CR.
//
// MPI & residency: calls RankActiveParticleTable::global_count (collective) and iterates
// rank-local entries without accessing baryon arrays on grids.
template <class active_particle_class>
int ActiveParticleType_RadiationParticle::BeforeEvolveLevel(
    HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
    LevelHierarchyEntry *LevelArray[], int ThisLevel, bool CallEvolvePhotons,
    int TotalStarParticleCountPrevious[], int RadiationParticleID) {
  FLOAT Time = LevelArray[ThisLevel]->GridData->ReturnTime();
  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);

  Real current_redshift = 0.0;
  FLOAT a = 0.0, dadt = 0.0;
  InitData *node = Root;
  CosmologyComputeExpansionFactor(Time, &a, &dadt);
  current_redshift = (1 + InitialRedshift) / a - 1;
  CR = current_redshift;

  auto &ap_table = enzo::particles::RankActiveParticleTable::instance();
  const int nParticles = ap_table.global_count(LevelArray, RadiationParticleID);
  const auto &local_rps = ap_table.entries(RadiationParticleID);
  /* 
   * First lets see if its time to create this particle yet 
   * If a particle is ready mark it as alive
   */
#ifdef TRANSFER
  bool any_node_active = false;
#endif
  while (node != NULL) {
    // creation time is given w.r.t. the current time
    if (current_redshift > node->Redshift) {
#if APDEBUG
      enzo::print(stderr,
                  "{}: Not ready to create Radiation source yet "
                  " - please try again later\n",
                  __FUNCTION__);
#endif
      node->Create = false;
    } else if (current_redshift <= node->Redshift_end) {
#if APDEBUG
      if (node->Alive == true)
        enzo::print(stderr,
                    "{}: P[{}]: Deleting Radiation Particle, "
                    "current redshift (created at z = {:f}) = {:f}\n",
                    __FUNCTION__, MyProcessorNumber, node->Redshift, current_redshift);
#endif
      node->Deleteme = true;
      node->Create = false;
    } else {
      if (nParticles >= NumberOfRadiationParticles) {  //Check that we don't duplicate
        node->Create = false;
      } else {
        node->Create = true;
      }
#ifdef TRANSFER
      any_node_active = true;
#endif
    }
    node = node->next;
  }

#ifdef TRANSFER
  if (any_node_active && CallEvolvePhotons) {
    // Convert photons s^-1 to RadiationSourceEntry::Luminosity units
    // ([# / s] * TimeUnits / LengthUnits^3).
    const double len_u = static_cast<double>(LengthUnits);
    const double LConv = static_cast<double>(TimeUnits) / (len_u * len_u * len_u);
    for (ActiveParticleType *base_ap : local_rps) {
      if (base_ap != nullptr && base_ap->IsARadiationSource(Time)) {
        auto *ThisParticle = static_cast<ActiveParticleType_RadiationParticle *>(base_ap);
        RadiationSourceEntry *source = ThisParticle->RadiationSourceInitialize();
        source->GridID = INT_UNDEFINED;
        source->GridLevel = INT_UNDEFINED;
        source->LifeTime = RadiationLifetime;
        source->Luminosity = RadiationPhotonsPerSecond * LConv;
        source->EnergyBins = RadiationSEDNumberOfBins;
        source->Energy = new Real[RadiationSEDNumberOfBins];
        source->SED = new Real[RadiationSEDNumberOfBins];
        source->Type = Isotropic;  //Can be Isotropic, Beamed or Episodic
        source->IsActiveParticle = true;
        for (int j = 0; j < RadiationSEDNumberOfBins; j++) {
          source->Energy[j] = RadiationEnergyBins[j];
          source->SED[j] = RadiationSED[j];
        }
        ActiveParticleHelpers::InsertGlobalRadiationSource(source);
      }
    }
  }
#endif

  if (APDEBUG) {
    for (ActiveParticleType *base_ap : local_rps) {
      if (base_ap != nullptr && base_ap->IsARadiationSource(Time)) {
        auto *ThisParticle = static_cast<ActiveParticleType_RadiationParticle *>(base_ap);
        ThisParticle->PrintInfo();
      }
    }
  }

  return SUCCESS;
}

// Spawns scheduled massless (Mass = 0, vel = 0) ActiveParticleType_RadiationParticle
// sources from the Root list on finest-level interior cells of thisgrid_orig where
// Create && !Alive, marks expired Deleteme && Alive nodes inactive, and invokes
// SetRadiationDefaults().
//
// Units: node Position coordinates are in code length units and mapped to 0-based grid
// indices (including ghost zones) tested against [GhostZones, GridDimension - GhostZones).
//
// Residency: calls RequireOnHost (kBaryons | kParticles, kReadWrite) on thisgrid_orig;
// local per-grid execution (returns early if CheckForParticleAction(Root) is false).
int ActiveParticleType_RadiationParticle::EvaluateFormation(grid *thisgrid_orig,
                                                            ActiveParticleFormationData &data) {
  if (thisgrid_orig != NULL) {
    thisgrid_orig->RequireOnHost(enzo::target::kBaryons | enzo::target::kParticles,
                                 enzo::target::AccessMode::kReadWrite);
  }
  if (CheckForParticleAction(Root) == false)
    return SUCCESS;  //No particle to form yet
  RadiationParticleGrid *thisGrid = static_cast<RadiationParticleGrid *>(thisgrid_orig);
  int i = 0;
  int GhostZones = thisGrid->GridStartIndex[0];
  int mindex = 0;
  int GridIndices[3] = {0, 0, 0};
  FLOAT edge[3], cellwidth = 0.0;
  InitData *node = Root, *curnode = NULL;
  FLOAT ppos[3];
  int GridDimension[3] = {thisGrid->GridDimension[0], thisGrid->GridDimension[1],
                          thisGrid->GridDimension[2]};

  /* Covenience local */
  edge[0] = thisGrid->CellLeftEdge[0][0];
  edge[1] = thisGrid->CellLeftEdge[1][0];
  edge[2] = thisGrid->CellLeftEdge[2][0];
  cellwidth = thisGrid->CellWidth[0][0];
  while (node != NULL) {
    //Check for the first time
    if (node->Create == true && node->Alive == false) {
      for (i = 0; i < 3; i++)
        ppos[i] = node->Position[i];
      /* Find the indices in the grid */
      GetGridIndices(ppos, edge, cellwidth, GridIndices);

      /* Only if the indices are all good-looking, and if this 
	 grid is at the finest level in the hierarchy, then 
	 insert the particles; otherwise, this particle should 
	 be created in one of the other grids! */

      if ((GridIndices[0] >= GhostZones) && (GridIndices[0] < (GridDimension[0] - GhostZones)) &&
          (GridIndices[1] >= GhostZones) && (GridIndices[1] < (GridDimension[1] - GhostZones)) &&
          (GridIndices[2] >= GhostZones) && (GridIndices[2] < (GridDimension[2] - GhostZones))) {
        mindex = (GridIndices[2] * GridDimension[1] + GridIndices[1]) * GridDimension[0] +
                 GridIndices[0];

        if (thisGrid->BaryonField[thisGrid->NumberOfBaryonFields][mindex] == 0.0) {
          /*
	   * ====================================================================
	   * PARTICLE CREATION
	   * ====================================================================
	   */
          ActiveParticleType_RadiationParticle *np = new ActiveParticleType_RadiationParticle();
          data.NumberOfNewParticles++;
          data.NewParticles.insert(*np);
          np->BirthTime = thisGrid->Time;

          //Mass
          np->Mass = 0.0;  //massless source particles

          //Positions
          np->pos[0] = ppos[0];
          np->pos[1] = ppos[1];
          np->pos[2] = ppos[2];

          // Velocities are initialised to zero
          np->vel[0] = 0.0;
          np->vel[1] = 0.0;
          np->vel[2] = 0.0;
          np->RadiationLifetime = RadiationSourceLifeTime;
          np->type = np->GetEnabledParticleID();  //PARTICLE_TYPE_RAD;
          np->level = data.level;
          np->GridID = data.GridID;
          np->CurrentGrid = thisGrid;

          enzo::print(stdout,
                      "{}: A radiation particle inserted at ({:f},{:f},{:f}) "
                      "with v=({:f},{:f},{:f}), m={:f}, type={}, "
                      "redshift = {:f}\n",
                      __FUNCTION__, np->pos[0], np->pos[1], np->pos[2], np->vel[0], np->vel[1],
                      np->vel[2], np->Mass, np->type, CR);
          np->Metallicity = 0.0;
          node->Alive = true;
        }  // refinement field
      }  // indices all OK
    }
    curnode = node;
    node = node->next;
    if (curnode->Deleteme == true && curnode->Alive == true) {
      enzo::print(stderr,
                  "{}: A radiation particle was made inactive "
                  "({:f},{:f},{:f}) "
                  "redshift = {:f}\n",
                  __FUNCTION__, curnode->Position[0], curnode->Position[1], curnode->Position[2],
                  CR);
      fflush(stderr);
      curnode->Alive = false;
      /* Delete Radiation Source from Global List */
    } else {
    }

  }  //end while
  /*
   * This is not ideal but if RadiativeTransfer is turned on 
   * midrun then the RT values are all zero rather than 
   * their default values. Here we set the RT values to 
   * defaults suitable for the radiation particle. 
   */
  SetRadiationDefaults();

  if (APDEBUG && data.NumberOfNewParticles > 0) {
    enzo::print(stdout, "AP_RadiationParticle: Have created {} new particles\n",
                data.NumberOfNewParticles);
  }

  return SUCCESS;
}

/* 
 * Reset the acceleration here if the particle is going to be fixed in space
 */
int ActiveParticleType_RadiationParticle::ResetAcceleration(Real *ActiveParticleAcceleration) {
  if (FixedInSpace == TRUE) {
    *ActiveParticleAcceleration = 0.0;
  }
  return SUCCESS;
}

/*
 * Get the Cell indices given the positions and the cell bounds. 
 */
void ActiveParticleType_RadiationParticle::GetGridIndices(const FLOAT *position,
                                                          const FLOAT *GridLeftEdge, Real CellWidth,
                                                          int out_indices[3]) {
  out_indices[0] = (int)((position[0] - GridLeftEdge[0]) / CellWidth);
  out_indices[1] = (int)((position[1] - GridLeftEdge[1]) / CellWidth);
  out_indices[2] = (int)((position[2] - GridLeftEdge[2]) / CellWidth);
}

// Populates default global RadiativeTransfer* parameters whenever TRANSFER is compiled
// and RadiativeTransfer == TRUE while individual fields remain zero/unset (e.g., when
// radiative transfer is enabled mid-run). Mutates globals only; no grid or MPI calls.
void ActiveParticleType_RadiationParticle::SetRadiationDefaults() {
#ifdef TRANSFER
  if (RadiativeTransfer == TRUE) {
    if (RadiativeTransferInitialHEALPixLevel == 0)
      RadiativeTransferInitialHEALPixLevel = 2;
    if (RadiativeTransferPropagationSpeedFraction == 0)
      RadiativeTransferPropagationSpeedFraction = 1.0;
    if (RadiativeTransferRaysPerCell == 0.0)
      RadiativeTransferRaysPerCell = 5.1;
    if (RadiativeTransferCoupledRateSolver == 0)
      RadiativeTransferCoupledRateSolver = 1;
    if (RadiativeTransferFluxBackgroundLimit == 0.0)
      RadiativeTransferFluxBackgroundLimit = 0.1;
    if (RadiativeTransferSplitPhotonRadius == 0)
      RadiativeTransferSplitPhotonRadius = FLOAT_UNDEFINED;  // kpc
    if (RadiativeTransferPhotonMergeRadius == 0.0)
      RadiativeTransferPhotonMergeRadius = 10.0;
    if (RadiativeTransferTimestepVelocityLimit == 0.0)
      RadiativeTransferTimestepVelocityLimit = 100.0;
    if (RadiativeTransferAdaptiveTimestep == FALSE)
      RadiativeTransferAdaptiveTimestep = TRUE;
    if (RadiativeTransferPeriodicBoundary == 0)
      RadiativeTransferPeriodicBoundary = 1;
  }
  return;
#endif
}

bool ActiveParticleType_RadiationParticle::IsARadiationSource(FLOAT Time) {
  return true;
}

// Allocates the RadiationNumSources-node InitData linked list at Root, reads
// RadiationSourcesFileName on ROOT_PROCESSOR only via read_text_file_rank0_bcast, and
// parses non-comment lines into (Position[3], Redshift, Redshift_end) with Position in
// code length units. Frees the allocated list and returns FAIL if the file cannot open;
// malformed lines are logged on ROOT_PROCESSOR and skipped.
int ActiveParticleType_RadiationParticle::ReadRadiationParameterFile() {
  int i = 0;
  char line[MAX_LINE_LENGTH];

  InitData *node = NULL, *pnode = NULL, *cnode = NULL;
  pnode = NULL;
  //Create nodes for LL
  for (i = 0; i < RadiationNumSources; i++) {
    node = new InitData;
    node->Redshift = 0.0;
    node->Redshift_end = 0.0;
    node->Create = false;
    node->Alive = false;
    node->Deleteme = false;
    node->next = NULL;
    if (pnode)
      pnode->next = node;
    else
      Root = node;
    pnode = node;
  }
  /* Read the file on rank 0 only and broadcast to all ranks */
  std::string table_text;
  if (!enzo::read_text_file_rank0_bcast(RadiationSourcesFileName, table_text)) {
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr, "{}: Error opening file {}\n", __FUNCTION__, RadiationSourcesFileName);
    }
    while (Root != NULL) {
      InitData *next = Root->next;
      delete Root;
      Root = next;
    }
    return FAIL;
  }

  enzo::MemoryLineReader reader(table_text);
  cnode = Root;
  i = 0;
  while (cnode != NULL && i < RadiationNumSources && reader.getline(line, MAX_LINE_LENGTH)) {
    if (line[0] != '#' && strlen(line) > 1) {
      /* order: Position[3], Creation redshift, Deletion Redshift */
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print(stdout, "line = {}\n", line);
      }
      if (enzo::scan_values(line, cnode->Position[0], cnode->Position[1], cnode->Position[2],
                            cnode->Redshift, cnode->Redshift_end) < NUMPARAMS) {
        if (MyProcessorNumber == ROOT_PROCESSOR) {
          enzo::print(stderr, "{}: Unrecognised line found in {} - ignoring\n", __FUNCTION__,
                      RadiationSourcesFileName);
          enzo::print(stderr, "{}: line = {}\t length = {}\n", __FUNCTION__, line, strlen(line));
        }
        continue;
      }
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print(stdout, "Particle Positions = ({:f}, {:f}, {:f})\n", cnode->Position[0],
                    cnode->Position[1], cnode->Position[2]);
        enzo::print(stdout, "Particle will be created at z <= {:f}\n", cnode->Redshift);
        enzo::print(stdout, "Particle will be deleted at z <= {:f}\n", cnode->Redshift_end);
      }
      cnode = cnode->next;
      i++;
    }
  }
  return SUCCESS;
}

/* Check to see if we should form any radiation particle yet */
bool CheckForParticleAction(InitData *Root) {
  InitData *node = Root;
  while (node != NULL) {
    if (node->Create == true || node->Deleteme == true) {
      return true;
    }
    node = node->next;
  }
  return false;
}

ActiveParticleType_info *RegisterActiveParticle_RadiationParticle() {
  static ActiveParticleType_info *info =
      register_ptype<ActiveParticleType_RadiationParticle>("RadiationParticle");
  return info;
}

std::vector<ParticleAttributeHandler *> ActiveParticleType_RadiationParticle::AttributeHandlers;
