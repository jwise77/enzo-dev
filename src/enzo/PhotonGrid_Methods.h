/*-*-C++-*-*/
/*******************************************************************/
/*             Methods for handling Photon Packages                */
/*******************************************************************/

void SetOriginalProcessorNumber(int num) {
  OriginalProcessorNumber = num;
};
int ReturnOriginalProcessorNumber() {
  return OriginalProcessorNumber;
};
void DeleteSubgridMarker() {
  delete[] SubgridMarker;
  SubgridMarker = NULL;
};
void SetSubgridMarkerBorrowed(grid **sm) noexcept {
  SubgridMarker = sm;
};
bool HasSubgridMarker() const noexcept {
  return SubgridMarker != NULL;
};
void ResetActiveSubgridMarkerToSelf() noexcept {
  if (MyProcessorNumber != ProcessorNumber || SubgridMarker == NULL) {
    return;
  }
  const int d0 = GridDimension[0];
  const int d1 = GridDimension[1];
  const int i0 = GridStartIndex[0];
  const int nx = GridEndIndex[0] - i0 + 1;
  const int j0 = (GridRank > 1) ? GridStartIndex[1] : 0;
  const int j1 = (GridRank > 1) ? GridEndIndex[1] : 0;
  const int k0 = (GridRank > 2) ? GridStartIndex[2] : 0;
  const int k1 = (GridRank > 2) ? GridEndIndex[2] : 0;
  for (int k = k0; k <= k1; ++k) {
    for (int j = j0; j <= j1; ++j) {
      std::fill_n(SubgridMarker + (k * d1 + j) * d0 + i0, nx, this);
    }
  }
};
void PrepareSubgridMarkerSelf(bool zero_ghosts) {
  if (MyProcessorNumber != ProcessorNumber) {
    return;
  }
  std::size_t sz = 1u;
  for (int dim = 0; dim < GridRank; ++dim) {
    sz *= static_cast<std::size_t>(GridDimension[dim]);
  }
  if (SubgridMarker == NULL) {
    SubgridMarker = new grid *[sz];
  }
  if (zero_ghosts) {
    std::fill_n(SubgridMarker, sz, static_cast<grid *>(NULL));
  }
  ResetActiveSubgridMarkerToSelf();
};
bool CanSelfWrapSubgridMarker() const noexcept {
  for (int dim = 0; dim < GridRank; ++dim) {
    const FLOAT dw = DomainRightEdge[dim] - DomainLeftEdge[dim];
    const FLOAT span = static_cast<FLOAT>(GridDimension[dim]) * CellWidth[dim][0];
    if (span >= dw - CellWidth[dim][0]) {
      return true;
    }
  }
  return false;
};

/* Identify radiation pressure fields */

int IdentifyRadiationPressureFields(int &RPresNum1, int &RPresNum2, int &RPresNum3);

/* Photons: Move PhotonPackages from FromGrids[] to this one */

int MoveAllPhotonPackages(int NumberOfGrids, grid *FromGrid[]);

/* Photons: Computes photon timestep */

Real ComputePhotonTimestep(void);
Real ComputePhotonTimestepHII(Real DensityUnits, Real LengthUnits, Real VelocityUnits, Real aye,
                              Real Ifront_kph);
Real ComputePhotonTimestepTau(Real DensityUnits, Real LengthUnits, Real VelocityUnits, Real aye);

/* Photons: return number of PhotonPackages. */

int ReturnNumberOfPhotonPackages(void) {
  return NumberOfPhotonPackages;
};

/* Photons: return PhotonPackageSoA containers. */

PhotonPackageSoA &ReturnPhotonPackages(void) {
  return PhotonPackages;
};

const PhotonPackageSoA &ReturnPhotonPackages(void) const {
  return PhotonPackages;
};

PhotonPackageSoA &ReturnFinishedPhotonPackages(void) {
  return FinishedPhotonPackages;
};

PhotonPackageSoA &ReturnPausedPhotonPackages(void) {
  return PausedPhotonPackages;
};

/* Photons: set number of photons. */

void SetNumberOfPhotonPackages(int num) {
  NumberOfPhotonPackages = num;
};

/* remove all photon packages */

int DeletePhotonPackages(int DeleteHeadPointer = FALSE);

/* Set Subgrid Marker field */

int SetSubgridMarkerFromSubgrid(grid *Subgrid);
int SetSubgridMarkerFromParent(grid *Parent, int level);
int SetSubgridMarkerFromSibling(grid *Sibling, FLOAT EdgeOffset[MAX_DIMENSION]);
int SubgridMarkerPostParallel(HierarchyEntry **Grids[], int *NumberOfGrids);
int SubgridMarkerPostParallelGZ(grid *Parent, HierarchyEntry **Grids[], int *NumberOfGrids);
int SetSubgridMarkerIsolatedBoundaries(void);
int CheckSubgridMarker(void);

/* Initialize photoionization and heating fields  */

int InitializeRadiativeTransferFields(bool skip_kdiss_h2i = false);
static int InitializeRadiativeTransferFieldsBatch(grid *const *grids, int ngrids,
                                                  bool skip_kdiss_h2i = false);

/* Functions to calculate the H2II cross section */
Real LookUpCrossSectionH2II(Real hnu, Real T);

/* Tools for setting up temperature field for H2I Shielding */

int InitializeTemperatureFieldForH2Shield(void);
int FinalizeTemperatureFieldForH2Shield(void);
int GetTemperatureFieldNumberForH2Shield(void);

/* Tools for setting up temperature field for H2II Cross Section  */

int InitializeTemperatureFieldForH2IICrossSection(void);
int FinalizeTemperatureFieldForH2IICrossSection(void);
int GetTemperatureFieldNumberForH2IICrossSection(void);

/* Tools for setting up temperature field for Compton heating */

int InitializeTemperatureFieldForComptonHeating(void);
int FinalizeTemperatureFieldForComptonHeating(void);
int GetTemperatureFieldNumberForComptonHeating(void);
int InitializeTemporaryTemperatureField(int slot);
int FinalizeTemporaryTemperatureField(int slot);

/* Flag cells to be refined by optical depth */

int FlagCellsToBeRefinedByOpticalDepth(void);

/* Add acceleration from radiation pressure */

int AddRadiationPressureAcceleration(void);

/* Communicate photon packages when rebuilding hierarchy */

int CommunicationSendPhotonPackages(grid *ToGrid, int ToProcessor, int ToNumber, int FromNumber);

int CommunicationSendSubgridMarker(grid *ToGrid, int ToProcessor);

int RadiationPresent(void) {
  return HasRadiation;
}
void SetRadiation(char value) {
  HasRadiation = value;
  if (value) {
    RTFieldsDirty = TRUE;
  }
}
int ReturnRTFieldsDirty(void) const {
  return RTFieldsDirty;
}
int ReturnOldRTFieldsDirty(void) const {
  return OldRTFieldsDirty;
}
void MarkRTFieldsDirty(void) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
  RTFieldsDirty = TRUE;
}
int ReturnKdissH2IDirty(void) const {
  return kdissH2IDirty;
}
int ReturnKdissH2IActiveNonZero(void) const {
  return kdissH2IActiveNonZero;
}
int ReturnOldKdissH2IDirty(void) const {
  return OldKdissH2IDirty;
}
// Mark the grid's H2I photodissociation field (kdissH2I) as stale and clear
// its cache generation token so downstream chemistry recomputes fresh rates.
// Uses atomic writes under _OPENMP for safe concurrent flagging on host.
void MarkKdissH2IDirty(void) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
  kdissH2IDirty = TRUE;
#ifdef _OPENMP
#pragma omp atomic write
#endif
  kdissH2ICacheGen = 0;
}
int GetRTGridFlatID(void) const {
  return RTGridFlatID;
}
void SetRTGridFlatID(int id) {
  RTGridFlatID = id;
}
std::uint64_t GetRTRaySegmentsLastStep(void) const noexcept {
  return RTRaySegmentsLastStep;
}
void SetRTRaySegmentsLastStep(std::uint64_t segs) noexcept {
  RTRaySegmentsLastStep = segs;
}
void AddRTRaySegmentsLastStep(std::uint64_t segs) noexcept {
  RTRaySegmentsLastStep += segs;
}
static int EvolvePhotonsSoADDA(HierarchyEntry **Grids[], const int *nGrids,
                               int local_stack_limit = -1);
static double GetLastRTWalkComputeSec() noexcept;

int MoveFinishedPhotonsBack(void);

Real ReturnTotalNumberOfRaySegments(int RaySegNum);

/************************************************************************
   FUNCTIONS FOR DEBUGGING PHOTON COUNTS
************************************************************************/
int ErrorCheckPhotonNumber(int level);
/************************************************************************
   END -- DEBUG FUNCTIONS
************************************************************************/

int CountPhotonNumber(void);

int CountRadiationCells(void);

Real Max_kph(int &ncells);

Real Min_kph(int &ncells);

Real ReturnMaximumkphIfront(void) {
  if (MyProcessorNumber == ProcessorNumber)
    return MaximumkphIfront;
  else
    return 0;
};

/* Compares min/max radiation field to estimate if there is an
   ionization front present in this grid. */

int DetectIonizationFrontApprox(Real TemperatureUnits);

/* Regrid a paused photon into its new spherical (HEALPix) grid
   point in preparation for merging. */

int RegridPausedPhotonPackage(PhotonRaySlot &ray, const enzo_rt::SuperSourceTable &ss_table,
                              grid *ParentGrid, grid **MoveToGrid, int &DeltaLevel, int &DeleteMe,
                              const Real *DomainWidth, const Real LightSpeed);

/* Trace a line thorugh the grid */

int TraceRay(int NumberOfSegments, FLOAT r, FLOAT x, FLOAT y, FLOAT z, FLOAT ux, FLOAT uy, FLOAT uz,
             FLOAT dr[], long cindex[], int ci[], int cj[], int ck[]);

int FindPhotonNewGrid(int cindex, FLOAT *r, const FLOAT *u, int *g, PhotonRaySlot &ray,
                      grid *&MoveToGrid, int &DeltaLevel, const Real *DomainWidth, int &DeleteMe,
                      grid *ParentGrid);

int PhotonPeriodicBoundary(int &cindex, FLOAT *r, int *g, FLOAT *s, PhotonRaySlot &ray,
                           grid *&MoveToGrid, const Real *DomainWidth, int &DeleteMe);

/* Create PhotonPackages for a given radiation sources   */

int Shine(RadiationSourceEntry *RadiationSource);

/* PhotonTest: Initialize grid allowing for up to ten sources  */

#define MAX_SPHERES 10
int PhotonTestInitializeGrid(
    int NumberOfSpheres, Real SphereRadius[MAX_SPHERES], Real SphereCoreRadius[MAX_SPHERES],
    Real SphereDensity[MAX_SPHERES], Real SphereTemperature[MAX_SPHERES],
    FLOAT SpherePosition[MAX_SPHERES][MAX_DIMENSION],
    Real SphereVelocity[MAX_SPHERES][MAX_DIMENSION], Real SphereFracKeplarianRot[MAX_SPHERES],
    Real SphereTurbulence[MAX_SPHERES], Real SphereCutOff[MAX_SPHERES],
    Real SphereAng1[MAX_SPHERES], Real SphereAng2[MAX_SPHERES], int SphereNumShells[MAX_SPHERES],
    int SphereType[MAX_SPHERES], int SphereConstantPressure[MAX_SPHERES],
    int SphereSmoothSurface[MAX_SPHERES], Real SphereSmoothRadius[MAX_SPHERES],
    Real SphereHII[MAX_SPHERES], Real SphereHeII[MAX_SPHERES], Real SphereHeIII[MAX_SPHERES],
    Real SphereH2I[MAX_SPHERES], int SphereUseParticles, Real UniformVelocity[MAX_DIMENSION],
    int SphereUseColour, Real InitialTemperature, int level, Real PhotonTestInitialFractionHII,
    Real PhotonTestInitialFractionHeII, Real PhotonTestInitialFractionHeIII,
    Real PhotonTestInitialFractionHM, Real PhotonTestInitialFractionH2I,
    Real PhotonTestInitialFractionH2II, int RefineByOpticalDepth, int TotalRefinement,
    char *DensityFilename, char *HIIFractionFilename, char *HeIIFractionFilename,
    char *HeIIIFractionFilename, char *TemperatureFilename);

int TestRadiatingStarParticleInitializeGrid(Real TestStarParticleStarMass, Real *Initialdt,
                                            FLOAT TestStarParticleStarVelocity[],
                                            FLOAT TestStarParticleStarPosition[],
                                            Real TestStarParticleDensity,
                                            Real TestStarParticleEnergy,
                                            Real TestStarParticleVelocity[]);

/************************************************************************/

int StarParticlesToRadSources(FLOAT Time, double ConversionFactor);

int ReassignSuperSources(void);

int FinalizeRadiationFields(void);
static int FinalizeRadiationFieldsBatch(grid *const *grids, int ngrids);

//***********************************************************************
// Routines for coupling to FLD solver

int DeleteEmissivity(void);
int CreateEmissivityLW(FLOAT TimeFLD, Real dtFLD);
int AddRadiationImpulse(int field, double Luminosity, double sigma, FLOAT BirthTime, FLOAT *pos);
