/*-*-C++-*-*/
/*******************************************************************/
/*             Methods for handling Photon Packages                */
/*******************************************************************/

void SetOriginalProcessorNumber(int num) { OriginalProcessorNumber = num; };
int ReturnOriginalProcessorNumber() { return OriginalProcessorNumber; };
void DeleteSubgridMarker() { delete [] SubgridMarker; SubgridMarker = NULL; };

/* Identify radiation pressure fields */

  int IdentifyRadiationPressureFields(int &RPresNum1, int &RPresNum2,
				      int &RPresNum3);

/* Photons: Move PhotonPackages from FromGrids[] to this one */

   int MoveAllPhotonPackages(int NumberOfGrids, grid* FromGrid[]);

/* Photons: Computes photon timestep */

   Real ComputePhotonTimestep(void);
   Real ComputePhotonTimestepHII(Real DensityUnits, Real LengthUnits,
				  Real VelocityUnits, Real aye, 
				  Real Ifront_kph);
   Real ComputePhotonTimestepTau(Real DensityUnits, Real LengthUnits,
				  Real VelocityUnits, Real aye);

/* Photons: return number of PhotonPackages. */

   int ReturnNumberOfPhotonPackages(void) {return NumberOfPhotonPackages;};

/* Photons: return PhotonPackage pointer. */

   PhotonPackageEntry *ReturnPhotonPackagePointer(void) 
   {return PhotonPackages;};

   PhotonPackageEntry *ReturnPausedPackagePointer(void) 
   {return PausedPhotonPackages;};

/* Photons: set number of photons. */

   void SetNumberOfPhotonPackages(int num) {NumberOfPhotonPackages = num;};

/* remove unused photon packages */ 

   int CleanUpMovedPhotonPackages(void);

/* remove all photon packages */ 

   int DeletePhotonPackages(int DeleteHeadPointer=FALSE);

/* sort photon linked lists */

   int PhotonSortLinkedLists(void);

/* Set Subgrid Marker field */

   int SetSubgridMarkerFromSubgrid(grid *Subgrid);
   int SetSubgridMarkerFromParent(grid *Parent, int level);
   int SetSubgridMarkerFromSibling(grid *Sibling, 
				   FLOAT EdgeOffset[MAX_DIMENSION]);
   int SubgridMarkerPostParallel(HierarchyEntry **Grids[], int *NumberOfGrids);
   int SubgridMarkerPostParallelGZ(grid *Parent, HierarchyEntry **Grids[],
				   int *NumberOfGrids);
   int SetSubgridMarkerIsolatedBoundaries(void);
   int CheckSubgridMarker(void);

/* Return Subgrid Marker for a position */

  int ReturnSubgridMarker(int &cindex, FLOAT x, FLOAT y, FLOAT z);

/* Initialize photoionization and heating fields  */
 
  int InitializeRadiativeTransferFields(void);
  int AllocateInterpolatedRadiation(void);

/* Function that handle the dissociation/ionization effects of photons */
int RadiativeTransferLWShielding(PhotonPackageEntry **PP, FLOAT &dP,
				 FLOAT thisDensity, FLOAT ddr, 
				 int cellindex,  Real LengthUnits,
				 int kdissH2INum, int TemperatureField,
				 Real geo_correction);

int RadiativeTransferLW(PhotonPackageEntry **PP, FLOAT &dP,
			int cellindex, Real tau, FLOAT photonrate, 
			Real geo_correction, int kdissH2INum);

int RadiativeTransferH2II(PhotonPackageEntry **PP,
			  int cellindex, Real tau, FLOAT photonrate, 
			  Real geo_correction, int kdissH2IINum);


int RadiativeTransferIR(PhotonPackageEntry **PP, FLOAT &dP,
			int cellindex, Real tau, FLOAT photonrate, 
			FLOAT *excessrate, Real geo_correction, 
			int kphHMNum, int gammaNum);

int RadiativeTransferIonization(PhotonPackageEntry **PP, FLOAT *dPi, int cellindex, 
				int species, Real tau, FLOAT photonrate, 
				FLOAT *excessrate, Real geo_correction,
				const int *kphNum, int gammaNum);

int RadiativeTransferXRays(PhotonPackageEntry **PP, FLOAT *dPi, int cellindex, 
			   int species, FLOAT ddr, Real tau, FLOAT geo_correction,
			   FLOAT photonrate, FLOAT *excessrate, Real *ion_factor2,
			   Real heat_factor, const int *kphNum, int gammaNum);

int RadiativeTransferComptonHeating(PhotonPackageEntry **PP, FLOAT *dPi, int cellindex, 
				    Real LengthUnits, FLOAT photonrate, 
				    int TemperatureField, FLOAT ddr, double dN, 
				    Real geo_correction, int gammaNum);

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

/* Flag cells to be refined by optical depth */

  int FlagCellsToBeRefinedByOpticalDepth(void);

/* Add acceleration from radiation pressure */

  int AddRadiationPressureAcceleration(void);

/* Initialize ionized sphere around a source */

  int InitializeSource(RadiationSourceEntry *RS);

/* Communicate photon packages when rebuilding hierarchy */

  int CommunicationSendPhotonPackages(grid *ToGrid, int ToProcessor,
				      int ToNumber, int FromNumber, 
				      PhotonPackageEntry **ToPP);

  int CommunicationSendSubgridMarker(grid *ToGrid, int ToProcessor);

/* Transport Photon Packages */ 

int TransportPhotonPackages(int level, int finest_level,
			    ListOfPhotonsToMove **PhotonsToMove, 
			    int GridNum, grid **Grids0, int nGrids0, 
			    grid *ParentGrid, grid *CurrentGrid);

int ElectronFractionEstimate(Real dt);
int RadiationPresent(void) { return HasRadiation; }
void SetRadiation(char value) { HasRadiation = value; }

void InitializePhotonPackages(void);
void ResetPhotonPackagePointer(void);
int MoveFinishedPhotonsBack(void);

Real ReturnTotalNumberOfRaySegments(int RaySegNum) {
  Real result = 0.0;
  int i,j,k,index;
  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      index = (k*GridDimension[1] + j)*GridDimension[0] + GridStartIndex[0];
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++)
	result += BaryonField[RaySegNum][index];
    }  // loop over grid
  return result;
}

/************************************************************************
   FUNCTIONS FOR DEBUGGING PHOTON COUNTS
************************************************************************/
int ErrorCheckSource(void);
int ErrorCheckPhotonNumber(int level);
int ReturnFinishedPhotonCount(void);
int ReturnRealPhotonCount(void);
/************************************************************************
   END -- DEBUG FUNCTIONS
************************************************************************/

int CountPhotonNumber(void);

int CountRadiationCells(void) {

  if (MyProcessorNumber != ProcessorNumber)
    return 0;
  
  int i, dim, ncells, size = 1;

  ncells = 0;

  int kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
  if (IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, 
				      kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum) == FAIL) {
    enzo::print(stdout, "Error in grid->IdentifyRadiativeTransferFields.\n");
    return 0;
  }
  
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];
  for (i = 0; i < size; i++)
    if (BaryonField[kphHINum][i] > 1) ncells++;

  return ncells;
}

Real Max_kph(int &ncells) {

  if (MyProcessorNumber != ProcessorNumber)
    return 0;

  int i, dim, size = 1;
  Real max_kph = 0;

  ncells = 0;

  int kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
  if (IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, 
				      kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum) == FAIL) {
    enzo::print(stdout, "Error in grid->IdentifyRadiativeTransferFields.\n");
    return 0;
  }
  
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];
  for (i = 0; i < size; i++) {
    if (BaryonField[kphHINum][i] > 0) ncells++;
    max_kph = max(max_kph, BaryonField[kphHINum][i]);
  }

  return max_kph;

};

Real Min_kph(int &ncells) {

  if (MyProcessorNumber != ProcessorNumber)
    return 0;

  int i, dim, size = 1;
  Real min_kph = 1e20;

  ncells = 0;

  int kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
  if (IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, 
				      kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum) == FAIL) {
    enzo::print(stdout, "Error in grid->IdentifyRadiativeTransferFields.\n");
    return 0;
  }
  
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];
  for (i = 0; i < size; i++) {
    if (BaryonField[kphHINum][i] > 0) {
      ncells++;
      min_kph = min(min_kph, BaryonField[kphHINum][i]);
    }
  }

  return min_kph;

};

Real ReturnMaximumkphIfront(void) { 
  if (MyProcessorNumber == ProcessorNumber)
    return MaximumkphIfront;
  else
    return 0;
};

/* Compares min/max radiation field to estimate if there is an
   ionization front present in this grid. */

int DetectIonizationFrontApprox(Real TemperatureUnits);

/* Merge any paused photons that have been stopped at the merging
   radius */

int MergePausedPhotonPackages(void);


/* Regrid a paused photon into its new spherical (HEALPix) grid
   point in preparation for merging. */

int RegridPausedPhotonPackage(PhotonPackageEntry** PP, grid* ParentGrid,
			      grid** MoveToGrid, int &DeltaLevel,
			      int &DeleteMe, const Real *DomainWidth,
			      const Real LightSpeed);

/* Trace a line thorugh the grid */

int TraceRay(int NumberOfSegments,
	     FLOAT r,
	     FLOAT x, FLOAT y, FLOAT z,
	     FLOAT ux, FLOAT uy, FLOAT uz,
	     FLOAT dr[],
	     long cindex[], int ci[], int cj[], int ck[]);

/* Walk Photon Package one by one */ 

int WalkPhotonPackage(PhotonPackageEntry **PP, 
		      grid **MoveToGrid, grid *ParentGrid, grid *CurrentGrid,
		      grid **Grids0, int nGrids0, int &DeleteMe, int &PauseMe, 
		      int &DeltaLevel, Real LightCrossingTime,Real LightSpeed,
		      int level, Real MinimumPhotonFlux);

int FindPhotonNewGrid(int cindex, FLOAT *r, double *u, int *g,
		      PhotonPackageEntry* &PP,
		      grid* &MoveToGrid, int &DeltaLevel,
		      const Real *DomainWidth, int &DeleteMe,
		      grid *ParentGrid);

int PhotonPeriodicBoundary(int &cindex, FLOAT *r, int *g, FLOAT *s,
			   PhotonPackageEntry* &PP, grid* &MoveToGrid, 
			   const Real *DomainWidth, int &DeleteMe);

/* Create PhotonPackages for a given radiation sources   */

int Shine(RadiationSourceEntry *RadiationSource);

/* PhotonTest: Initialize grid allowing for up to ten sources  */

#define MAX_SPHERES 10
int PhotonTestInitializeGrid(int NumberOfSpheres,
			     Real SphereRadius[MAX_SPHERES],
			     Real SphereCoreRadius[MAX_SPHERES],
			     Real SphereDensity[MAX_SPHERES],
			     Real SphereTemperature[MAX_SPHERES],
			     FLOAT SpherePosition[MAX_SPHERES][MAX_DIMENSION],
			     Real SphereVelocity[MAX_SPHERES][MAX_DIMENSION],
			     Real SphereFracKeplarianRot[MAX_SPHERES],
			     Real SphereTurbulence[MAX_SPHERES],
			     Real SphereCutOff[MAX_SPHERES],
			     Real SphereAng1[MAX_SPHERES],
			     Real SphereAng2[MAX_SPHERES],
			     int   SphereNumShells[MAX_SPHERES],
			     int   SphereType[MAX_SPHERES],
			     int   SphereConstantPressure[MAX_SPHERES],
			     int   SphereSmoothSurface[MAX_SPHERES],
			     Real SphereSmoothRadius[MAX_SPHERES],
			     Real SphereHII[MAX_SPHERES],
			     Real SphereHeII[MAX_SPHERES],
			     Real SphereHeIII[MAX_SPHERES],
			     Real SphereH2I[MAX_SPHERES],
			     int   SphereUseParticles,
			     Real UniformVelocity[MAX_DIMENSION],
			     int   SphereUseColour,
			     Real InitialTemperature, int level, 
			     Real PhotonTestInitialFractionHII, 
			     Real PhotonTestInitialFractionHeII,
			     Real PhotonTestInitialFractionHeIII, 
			     Real PhotonTestInitialFractionHM,
			     Real PhotonTestInitialFractionH2I, 
			     Real PhotonTestInitialFractionH2II,
			     int RefineByOpticalDepth,
			     int TotalRefinement,
			     char *DensityFilename,
			     char *HIIFractionFilename,
			     char *HeIIFractionFilename,
			     char *HeIIIFractionFilename,
			     char *TemperatureFilename);

int TestRadiatingStarParticleInitializeGrid(Real TestStarParticleStarMass, 
					 Real *Initialdt,
					 FLOAT TestStarParticleStarVelocity[],
					 FLOAT TestStarParticleStarPosition[],
           Real TestStarParticleDensity,
           Real TestStarParticleEnergy,
           Real TestStarParticleVelocity[]);

/************************************************************************/

int StarParticlesToRadSources(FLOAT Time, double ConversionFactor);
int ConvertToCellCenteredRadiation(void);

int ReassignSuperSources(void);

int CorrectRadiationIncompleteness(void);
int FinalizeRadiationFields(void);

//***********************************************************************
// Routines for coupling to FLD solver

int DeleteEmissivity(void);
int CreateEmissivityLW(Star *AllStars, FLOAT TimeFLD, Real dtFLD);
int AddRadiationImpulse(int field, double Luminosity, double sigma, 
			FLOAT BirthTime, FLOAT* pos);
