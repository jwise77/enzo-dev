/***********************************************************************
/
/ Accreting Particle
/
************************************************************************/

#ifdef USE_MPI
#endif

#include "preincludes.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "units.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ActiveParticle.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "CommunicationUtilities.h"
#include "communication.h"
#include "phys_constants.h"
#include "FofLib.h"
#define DEBUG 1
/* Prototypes */

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);

class ActiveParticleType_AccretingParticle : public ActiveParticleType {
 public:
  // Constructors
  ActiveParticleType_AccretingParticle(void) : ActiveParticleType() { AccretionRate = 0; };
  ActiveParticleType_AccretingParticle(ActiveParticleType_AccretingParticle *part)
      : ActiveParticleType(static_cast<ActiveParticleType *>(part)) {
    AccretionRate = part->AccretionRate;
  };
  ActiveParticleType *clone() {
    return static_cast<ActiveParticleType *>(new ActiveParticleType_AccretingParticle(this));
  };
  static Eint EvaluateFormation(grid *thisgrid_orig, ActiveParticleFormationData &data);
  static void DescribeSupplementalData(ActiveParticleFormationDataFlags &flags);
  static Eint EvaluateFeedback(grid *thisgrid_orig, ActiveParticleFormationData &data);
  template <class active_particle_class>
  static Eint BeforeEvolveLevel(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                                LevelHierarchyEntry *LevelArray[], Eint ThisLevel,
                                bool CallEvolvePhotons, Eint TotalStarParticleCountPrevious[],
                                Eint AccretingParticleID);
  template <class active_particle_class>
  static Eint AfterEvolveLevel(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                               LevelHierarchyEntry *LevelArray[], Eint ThisLevel,
                               Eint TotalStarParticleCountPrevious[], Eint AccretingParticleID);
  template <class active_particle_class>
  static Eint DepositMass(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                          LevelHierarchyEntry *LevelArray[], Eint ThisLevel,
                          Eint GalaxyParticleID) {
    return SUCCESS;
  };
  static Eint SetFlaggingField(LevelHierarchyEntry *LevelArray[], Eint level, Eint TopGridDims[],
                               Eint ActiveParticleID);

  static Eint ResetAcceleration(Real *ActiveParticleAcceleration);
  static Eint CreateParticle(grid *thisgrid_orig, ActiveParticleFormationData &supp_data,
                             Eint particle_index);
  static Eint InitializeParticleType();
  ENABLED_PARTICLE_ID_ACCESSOR
  bool IsARadiationSource(FLOAT Time);

  // sink helper routines

  template <class active_particle_class>
  static void MergeAccretingParticles(Eint *nParticles,
                                      ActiveParticleList<ActiveParticleType> &ParticleList,
                                      FLOAT LinkingLength, Eint *ngroups,
                                      LevelHierarchyEntry *LevelArray[], Eint ThisLevel,
                                      ActiveParticleList<active_particle_class> &MergedParticles);

  static Eint Accrete(Eint nParticles, ActiveParticleList<ActiveParticleType> &ParticleList,
                      Eint AccretionRadius, FLOAT dx, LevelHierarchyEntry *LevelArray[],
                      Eint ThisLevel);

  static Eint AccreteOntoAccretingParticle(grid *AccretionZone,
                                           ActiveParticleType_AccretingParticle *ThisParticle,
                                           FLOAT AccretionRadius);

  static Real OverflowFactor;
  static Eint AccretionRadius;  // in units of CellWidth on the maximum refinement level
  static Eint LinkingLength;    // Should be equal to AccretionRadius
  static Eint RadiationParticle;
  static double LuminosityPerSolarMass;
  static Eint RadiationSEDNumberOfBins;
  static Real *RadiationEnergyBins;
  static Real *RadiationSED;
  static Real RadiationLifetime;
  Real AccretionRate;
  static std::vector<ParticleAttributeHandler *> AttributeHandlers;
};

Eint GenerateGridArray(LevelHierarchyEntry *LevelArray[], Eint level, HierarchyEntry **Grids[]);

template <class active_particle_class>
void ActiveParticleType_AccretingParticle::MergeAccretingParticles(
    Eint *nParticles, ActiveParticleList<ActiveParticleType> &ParticleList, FLOAT LinkingLength,
    Eint *ngroups, LevelHierarchyEntry *LevelArray[], Eint ThisLevel,
    ActiveParticleList<active_particle_class> &MergedParticles) {
  Eint i, j;
  Eint dim;
  Eint GroupNumberAssignment[*nParticles];
  FLOAT *tempPos = NULL;
  Eint *groupsize = NULL;
  Eint **grouplist = NULL;

  HierarchyEntry **LevelGrids = NULL;

  Eint NumberOfGrids = GenerateGridArray(LevelArray, ThisLevel, &LevelGrids);

  /* Construct list of sink particle positions to pass to Foflist */
  FLOAT ParticleCoordinates[3 * (*nParticles)];
#if DEBUG
  Eint GridId = LevelArray[ThisLevel]->GridData->GetGridID();
  Eint GridLevel = LevelArray[ThisLevel]->GridData->GetLevel();
  enzo::print("{}: Grid {:p}\t GridID = {}\t GridLevel = {}\n", __FUNCTION__,
              static_cast<const void *>(LevelArray[ThisLevel]->GridData), GridId, GridLevel);
#endif
  for (i = 0; i < (*nParticles); i++) {
    tempPos = ParticleList[i]->ReturnPosition();
#if DEBUG
    enzo::print("{}: tempPos = {:p}\t tempPos = ({:f}, {:f}, {:f})\n", __FUNCTION__,
                static_cast<const void *>(tempPos), tempPos[0], tempPos[1], tempPos[2]);
#endif
    for (dim = 0; dim < 3; dim++)
      ParticleCoordinates[3 * i + dim] = tempPos[dim];
  }

  /* Find mergeable groups using an FOF search */
  enzo::print("LinkingLength = {:f}\n", LinkingLength);
  *ngroups = FofList((*nParticles), ParticleCoordinates, LinkingLength, GroupNumberAssignment,
                     &groupsize, &grouplist);

  MergedParticles.reserve(*ngroups);

  /* Merge the mergeable groups */

  for (i = 0; i < *ngroups; i++) {
    MergedParticles.copy_and_insert(
        *(static_cast<active_particle_class *>(ParticleList[grouplist[i][0]])));
    enzo::print("{}: groupsize[i] = {}\n", __FUNCTION__, groupsize[i]);
    if (groupsize[i] != 1) {
      for (j = 1; j < groupsize[i]; j++) {
        MergedParticles[i]->Merge(
            static_cast<active_particle_class *>(ParticleList[grouplist[i][j]]));
        enzo::print("Processor = {}\n",
                    MergedParticles[i]->ReturnCurrentGrid()->ReturnProcessorNumber());
        enzo::print("{}: grouplist[{}][{}] = {}\n", __FUNCTION__, i, j, grouplist[i][j]);
        if (ParticleList[grouplist[i][j]]->DisableParticle(
                LevelArray, MergedParticles[i]->ReturnCurrentGrid()->ReturnProcessorNumber()) ==
            FAIL) {
          ENZO_FAIL("MergeAccretingParticles: DisableParticle failed!\n");
        }
      }
    }
  }

  ParticleList.clear();

  free(groupsize);
  groupsize = NULL;
  for (i = 0; i < *ngroups; i++)
    free(grouplist[i]);
  free(grouplist);
  grouplist = NULL;

  /* Loop over the grids and check if any of the merged particles have
     moved. If so, disable the particle on the current grid and assign
     it to the new grid*/

  Eint NewGrid = -1;

  for (i = 0; i < *ngroups; i++) {
    if (MergedParticles[i]->ReturnCurrentGrid()->PointInGrid(
            MergedParticles[i]->ReturnPosition()) == false) {
      // Find the grid to transfer to
      for (j = 0; j < NumberOfGrids; j++) {
        if (LevelGrids[j]->GridData->PointInGrid(MergedParticles[i]->ReturnPosition())) {
          NewGrid = j;
          break;
        }
      }
      if (NewGrid == -1)
        ENZO_FAIL("Cannot assign particle to grid after merging!\n");
      Eint OldProc = MergedParticles[i]->CurrentGrid->ReturnProcessorNumber();
      active_particle_class *temp =
          static_cast<active_particle_class *>(MergedParticles[i]->clone());
      MergedParticles[i]->DisableParticle(LevelArray,
                                          LevelGrids[NewGrid]->GridData->ReturnProcessorNumber());
      if (LevelGrids[NewGrid]->GridData->AddActiveParticle(
              static_cast<ActiveParticleType *>(temp)) == FAIL)
        ENZO_FAIL("Active particle grid assignment failed!\n");
      if (MyProcessorNumber == OldProc) {
        MergedParticles.erase(i);
        MergedParticles.insert(*temp);
      } else if (MyProcessorNumber != temp->CurrentGrid->ReturnProcessorNumber())
        delete temp;
      MergedParticles[i]->AssignCurrentGrid(LevelGrids[NewGrid]->GridData);
    }
  }

  delete[] LevelGrids;

  *nParticles = *ngroups;
  // exit(-1);
}

Eint GenerateGridArray(LevelHierarchyEntry *LevelArray[], Eint level, HierarchyEntry **Grids[]);

Eint AssignActiveParticlesToGrids(ActiveParticleList<ActiveParticleType> &ParticleList,
                                  Eint nParticles, LevelHierarchyEntry *LevelArray[]);

template <class active_particle_class>
Eint ActiveParticleType_AccretingParticle::AfterEvolveLevel(
    HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
    LevelHierarchyEntry *LevelArray[], Eint ThisLevel, Eint TotalStarParticleCountPrevious[],
    Eint AccretingParticleID) {
  /* Accreting particles live on the maximum refinement level.  If we are on a lower level, this does not concern us */

  if (ThisLevel == MaximumRefinementLevel) {
    /* Generate a list of all sink particles in the simulation box */
    Eint i, nParticles, NumberOfMergedParticles;
    ActiveParticleList<ActiveParticleType> ParticleList;

    ActiveParticleFindAll(LevelArray, &nParticles, AccretingParticleID, ParticleList);

    /* Return if there are no accreting particles */

    if (nParticles == 0)
      return SUCCESS;

    /* Calculate CellWidth on maximum refinement level */

    // This assumes a cubic box and may not work for simulations with MinimumMassForRefinementLevelExponent
    FLOAT dx =
        (DomainRightEdge[0] - DomainLeftEdge[0]) /
        (MetaData->TopGridDims[0] * enzo::pow(FLOAT(RefineBy), FLOAT(MaximumRefinementLevel)));

    /* Do Merging   */

    ActiveParticleList<active_particle_class> MergedParticles;

    /* Generate new merged list of sink particles */

    MergeAccretingParticles<active_particle_class>(&nParticles, ParticleList, LinkingLength * dx,
                                                   &NumberOfMergedParticles, LevelArray, ThisLevel,
                                                   MergedParticles);

    ParticleList.clear();

    // Do merging twice to catch pathological cases where merging
    // leaves multiple sinks inside the same accretion zone.

    for (i = 0; i < NumberOfMergedParticles; i++) {
      ParticleList.copy_and_insert(*(static_cast<ActiveParticleType *>(MergedParticles[i])));
    }

    MergedParticles.clear();

    MergeAccretingParticles<active_particle_class>(&nParticles, ParticleList, LinkingLength * dx,
                                                   &NumberOfMergedParticles, LevelArray, ThisLevel,
                                                   MergedParticles);

    ParticleList.clear();

    if (debug)
      enzo::print("Number of particles after merging: {}\n", NumberOfMergedParticles);

    /* Assign local particles to grids */

    ParticleList.reserve(NumberOfMergedParticles);

    // need to use a bit of redirection because C++ pointer arrays have
    // trouble with polymorphism
    for (i = 0; i < NumberOfMergedParticles; i++) {
      ParticleList.copy_and_insert(*(static_cast<ActiveParticleType *>(MergedParticles[i])));
    }

    if (AssignActiveParticlesToGrids(ParticleList, NumberOfMergedParticles, LevelArray) == FAIL)
      return FAIL;

    ParticleList.clear();
    MergedParticles.clear();

    /* Regenerate the global active particle list */

    ActiveParticleFindAll(LevelArray, &nParticles, AccretingParticleID, ParticleList);

    /* Do accretion */
    if (Accrete(nParticles, ParticleList, AccretionRadius, dx, LevelArray, ThisLevel) == FAIL)
      ENZO_FAIL("Accreting Particle accretion failed. \n");

    if (AssignActiveParticlesToGrids(ParticleList, NumberOfMergedParticles, LevelArray) == FAIL)
      return FAIL;

    ParticleList.clear();
  }

  return SUCCESS;
}
