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

#define APDEBUG 0
#define NUMPARAMS 5
#define RadiationSourceLifeTime 1e10  //i.e. infinite

/* We need to make sure that we can operate on the grid, so this dance is
 * necessary to make sure that grid is 'friend' to this particle type. */

class RadiationParticleGrid : private grid {
  friend class ActiveParticleType_RadiationParticle;
};

//Initialize static variables
Eint ActiveParticleType_RadiationParticle::RadiationNumSources = INT_UNDEFINED;
InitData *ActiveParticleType_RadiationParticle::Root = NULL;
Eint ActiveParticleType_RadiationParticle::RadiationSEDNumberOfBins = INT_UNDEFINED;
Real *ActiveParticleType_RadiationParticle::RadiationEnergyBins = NULL;
Real *ActiveParticleType_RadiationParticle::RadiationSED = NULL;
Real ActiveParticleType_RadiationParticle::RadiationLifetime = FLOAT_UNDEFINED;
Real ActiveParticleType_RadiationParticle::RadiationPhotonsPerSecond = FLOAT_UNDEFINED;
bool ActiveParticleType_RadiationParticle::FixedInSpace = TRUE;
//Redshift
Real CR = 0.0;

Eint ActiveParticleType_RadiationParticle::InitializeParticleType() {
  RadiationNumSources = NumberOfRadiationParticles;
  RadiationSEDNumberOfBins = NumberOfEnergyBins;
  RadiationEnergyBins = new Real[RadiationSEDNumberOfBins];
  RadiationSED = new Real[RadiationSEDNumberOfBins];
  for (Eint i = 0; i < RadiationSEDNumberOfBins; i++) {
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

template <class active_particle_class>
Eint ActiveParticleType_RadiationParticle::BeforeEvolveLevel(
    HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
    LevelHierarchyEntry *LevelArray[], Eint ThisLevel, bool CallEvolvePhotons,
    Eint TotalStarParticleCountPrevious[], Eint RadiationParticleID) {
  FLOAT Time = LevelArray[ThisLevel]->GridData->ReturnTime();
  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);

  Real current_redshift = 0.0;
  FLOAT a = 0.0, dadt = 0.0;
  InitData *node = Root;
  ActiveParticleList<ActiveParticleType> RadiationParticleList;
  Eint nParticles = 0, ipart = 0;
  CosmologyComputeExpansionFactor(Time, &a, &dadt);
  current_redshift = (1 + InitialRedshift) / a - 1;
  CR = current_redshift;

  ActiveParticleFindAll(LevelArray, &nParticles, RadiationParticleID, RadiationParticleList);
  /* 
   * First lets see if its time to create this particle yet 
   * If a particle is ready mark it as alive
   */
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
      /* Set up radiative transfer variables */
#ifdef TRANSFER
      if (CallEvolvePhotons) {
        const double LConv = (double)TimeUnits / pow(LengthUnits, 3);
        ActiveParticleFindAll(LevelArray, &nParticles, RadiationParticleID, RadiationParticleList);
        RadiationSourceEntry *source;
        ActiveParticleType_RadiationParticle *ThisParticle;
        for (ipart = 0; ipart < nParticles; ipart++) {
          if (RadiationParticleList[ipart]->IsARadiationSource(Time)) {
            ThisParticle =
                static_cast<ActiveParticleType_RadiationParticle *>(RadiationParticleList[ipart]);
            source = ThisParticle->RadiationSourceInitialize();
            source->LifeTime = RadiationLifetime;
            source->Luminosity = RadiationPhotonsPerSecond * LConv;
            source->EnergyBins = RadiationSEDNumberOfBins;
            source->Energy = new Real[RadiationSEDNumberOfBins];
            source->SED = new Real[RadiationSEDNumberOfBins];
            source->Type = Isotropic;  //Can be Isotropic, Beamed or Episodic
            source->IsActiveParticle = true;
            for (Eint j = 0; j < RadiationSEDNumberOfBins; j++) {
              source->Energy[j] = RadiationEnergyBins[j];
              source->SED[j] = RadiationSED[j];
            }
            if (GlobalRadiationSources->NextSource != NULL)
              GlobalRadiationSources->NextSource->PreviousSource = source;
            GlobalRadiationSources->NextSource = source;
          }
        }
      }
#endif
    }
    node = node->next;
  }

  if (APDEBUG) {
    ActiveParticleFindAll(LevelArray, &nParticles, RadiationParticleID, RadiationParticleList);
    ActiveParticleType_RadiationParticle *ThisParticle;
    for (ipart = 0; ipart < nParticles; ipart++) {
      if (RadiationParticleList[ipart]->IsARadiationSource(Time)) {
        ThisParticle =
            static_cast<ActiveParticleType_RadiationParticle *>(RadiationParticleList[ipart]);

        ThisParticle->PrintInfo();
      }
    }
  }

  return SUCCESS;
}

Eint ActiveParticleType_RadiationParticle::EvaluateFormation(grid *thisgrid_orig,
                                                             ActiveParticleFormationData &data) {
  if (CheckForParticleAction(Root) == false)
    return SUCCESS;  //No particle to form yet
  RadiationParticleGrid *thisGrid = static_cast<RadiationParticleGrid *>(thisgrid_orig);
  Eint i = 0;
  Eint GhostZones = thisGrid->GridStartIndex[0];
  Eint mindex = 0;
  Eint *GridIndices = NULL;
  FLOAT edge[3], cellwidth = 0.0;
  InitData *node = Root, *curnode = NULL;
  FLOAT ppos[3];
  Eint GridDimension[3] = {thisGrid->GridDimension[0], thisGrid->GridDimension[1],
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
      GridIndices = GetGridIndices(ppos, edge, cellwidth);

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

// Radiation particle Feedback - done through Radiative Transfer
Eint ActiveParticleType_RadiationParticle::EvaluateFeedback(
    grid *thisgrid_orig, ActiveParticleFormationData &supp_data) {
  return SUCCESS;
}

Eint ActiveParticleType_RadiationParticle::SetFlaggingField(LevelHierarchyEntry *LevelArray[],
                                                            Eint level, Eint TopGridDims[],
                                                            Eint PopIIIParticleID) {
  return SUCCESS;
}

/* 
 * Reset the acceleration here if the particle is going to be fixed in space
 */
Eint ActiveParticleType_RadiationParticle::ResetAcceleration(Real *ActiveParticleAcceleration) {
  if (FixedInSpace == TRUE) {
    *ActiveParticleAcceleration = 0.0;
  }
  return SUCCESS;
}

/*
 * For brute force creation of a particle. Useful for converting from 
 * star objects to active particles.
 */
Eint ActiveParticleType_RadiationParticle::CreateParticle(grid *thisgrid_orig,
                                                          ActiveParticleFormationData &supp_data,
                                                          Eint particle_index) {
  return SUCCESS;
}

void ActiveParticleType_RadiationParticle::DescribeSupplementalData(
    ActiveParticleFormationDataFlags &flags) {
  /*
   * For every entry in the ActiveparticleFormationData struct, we have a bool
   * here. If a flag is set to true, some derived data is calculated and attached
   * to the ActiveParticleFormationData struct.
   *
   * DarkMatterDensity, CoolingTime, Temperature, MetalField, H2Fraction, and
   * CoolingRate return an array containing the quantity. Since it is sometimes expensive
   * to cache these fields, they should only be turned on if your formation or feedback
   * algorithm require it.
   */

  flags.DarkMatterDensity = false;
  flags.CoolingTime = false;
  flags.Temperature = false;
  flags.MetalField = false;
  flags.H2Fraction = false;
  flags.CoolingRate = false;
}

/*
 * Get the Cell indices given the positions and the cell bounds. 
 */
Eint *ActiveParticleType_RadiationParticle::GetGridIndices(FLOAT *position, FLOAT *GridLeftEdge,
                                                           Real CellWidth) {
  static Eint ind[3];
  ind[0] = (Eint)((position[0] - GridLeftEdge[0]) / CellWidth);
  ind[1] = (Eint)((position[1] - GridLeftEdge[1]) / CellWidth);
  ind[2] = (Eint)((position[2] - GridLeftEdge[2]) / CellWidth);
  return ind;
}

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

Eint ActiveParticleType_RadiationParticle::ReadRadiationParameterFile() {
  Eint i = 0;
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
