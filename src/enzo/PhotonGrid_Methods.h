/*-*-C++-*-*/
/*******************************************************************/
/*             Methods for handling Photon Packages                */
/*******************************************************************/

void SetOriginalProcessorNumber(Eint num) {
  OriginalProcessorNumber = num;
};
Eint ReturnOriginalProcessorNumber() {
  return OriginalProcessorNumber;
};
void DeleteSubgridMarker() {
  delete[] SubgridMarker;
  SubgridMarker = NULL;
};

/* Identify radiation pressure fields */

Eint IdentifyRadiationPressureFields(Eint &RPresNum1, Eint &RPresNum2, Eint &RPresNum3);

/* Photons: Move PhotonPackages from FromGrids[] to this one */

Eint MoveAllPhotonPackages(Eint NumberOfGrids, grid *FromGrid[]);

/* Photons: Computes photon timestep */

Real ComputePhotonTimestep(void);
Real ComputePhotonTimestepHII(Real DensityUnits, Real LengthUnits, Real VelocityUnits, Real aye,
                              Real Ifront_kph);
Real ComputePhotonTimestepTau(Real DensityUnits, Real LengthUnits, Real VelocityUnits, Real aye);

/* Photons: return number of PhotonPackages. */

Eint ReturnNumberOfPhotonPackages(void) {
  return NumberOfPhotonPackages;
};

/* Photons: return PhotonPackage pointer. */

PhotonPackageEntry *ReturnPhotonPackagePointer(void) {
  return PhotonPackages;
};

PhotonPackageEntry *ReturnPausedPackagePointer(void) {
  return PausedPhotonPackages;
};

/* Photons: set number of photons. */

void SetNumberOfPhotonPackages(Eint num) {
  NumberOfPhotonPackages = num;
};

/* remove unused photon packages */

Eint CleanUpMovedPhotonPackages(void);

/* remove all photon packages */

Eint DeletePhotonPackages(Eint DeleteHeadPointer = FALSE);

/* sort photon linked lists */

Eint PhotonSortLinkedLists(void);

/* Set Subgrid Marker field */

Eint SetSubgridMarkerFromSubgrid(grid *Subgrid);
Eint SetSubgridMarkerFromParent(grid *Parent, Eint level);
Eint SetSubgridMarkerFromSibling(grid *Sibling, FLOAT EdgeOffset[MAX_DIMENSION]);
Eint SubgridMarkerPostParallel(HierarchyEntry **Grids[], Eint *NumberOfGrids);
Eint SubgridMarkerPostParallelGZ(grid *Parent, HierarchyEntry **Grids[], Eint *NumberOfGrids);
Eint SetSubgridMarkerIsolatedBoundaries(void);
Eint CheckSubgridMarker(void);

/* Return Subgrid Marker for a position */

Eint ReturnSubgridMarker(Eint &cindex, FLOAT x, FLOAT y, FLOAT z);

/* Initialize photoionization and heating fields  */

Eint InitializeRadiativeTransferFields(void);
Eint AllocateInterpolatedRadiation(void);

/* Function that handle the dissociation/ionization effects of photons */
Eint RadiativeTransferLWShielding(PhotonPackageEntry **PP, FLOAT &dP, FLOAT thisDensity, FLOAT ddr,
                                  Eint cellindex, Real LengthUnits, Eint kdissH2INum,
                                  Eint TemperatureField, Real geo_correction);

Eint RadiativeTransferLW(PhotonPackageEntry **PP, FLOAT &dP, Eint cellindex, Real tau,
                         FLOAT photonrate, Real geo_correction, Eint kdissH2INum);

Eint RadiativeTransferH2II(PhotonPackageEntry **PP, Eint cellindex, Real tau, FLOAT photonrate,
                           Real geo_correction, Eint kdissH2IINum);

Eint RadiativeTransferIR(PhotonPackageEntry **PP, FLOAT &dP, Eint cellindex, Real tau,
                         FLOAT photonrate, FLOAT *excessrate, Real geo_correction, Eint kphHMNum,
                         Eint gammaNum);

Eint RadiativeTransferIonization(PhotonPackageEntry **PP, FLOAT *dPi, Eint cellindex, Eint species,
                                 Real tau, FLOAT photonrate, FLOAT *excessrate, Real geo_correction,
                                 const Eint *kphNum, Eint gammaNum);

Eint RadiativeTransferXRays(PhotonPackageEntry **PP, FLOAT *dPi, Eint cellindex, Eint species,
                            FLOAT ddr, Real tau, FLOAT geo_correction, FLOAT photonrate,
                            FLOAT *excessrate, Real *ion_factor2, Real heat_factor,
                            const Eint *kphNum, Eint gammaNum);

Eint RadiativeTransferComptonHeating(PhotonPackageEntry **PP, FLOAT *dPi, Eint cellindex,
                                     Real LengthUnits, FLOAT photonrate, Eint TemperatureField,
                                     FLOAT ddr, double dN, Real geo_correction, Eint gammaNum);

/* Functions to calculate the H2II cross section */
Real LookUpCrossSectionH2II(Real hnu, Real T);

/* Tools for setting up temperature field for H2I Shielding */

Eint InitializeTemperatureFieldForH2Shield(void);
Eint FinalizeTemperatureFieldForH2Shield(void);
Eint GetTemperatureFieldNumberForH2Shield(void);

/* Tools for setting up temperature field for H2II Cross Section  */

Eint InitializeTemperatureFieldForH2IICrossSection(void);
Eint FinalizeTemperatureFieldForH2IICrossSection(void);
Eint GetTemperatureFieldNumberForH2IICrossSection(void);

/* Tools for setting up temperature field for Compton heating */

Eint InitializeTemperatureFieldForComptonHeating(void);
Eint FinalizeTemperatureFieldForComptonHeating(void);
Eint GetTemperatureFieldNumberForComptonHeating(void);

/* Flag cells to be refined by optical depth */

Eint FlagCellsToBeRefinedByOpticalDepth(void);

/* Add acceleration from radiation pressure */

Eint AddRadiationPressureAcceleration(void);

/* Initialize ionized sphere around a source */

Eint InitializeSource(RadiationSourceEntry *RS);

/* Communicate photon packages when rebuilding hierarchy */

Eint CommunicationSendPhotonPackages(grid *ToGrid, Eint ToProcessor, Eint ToNumber, Eint FromNumber,
                                     PhotonPackageEntry **ToPP);

Eint CommunicationSendSubgridMarker(grid *ToGrid, Eint ToProcessor);

/* Transport Photon Packages */

Eint TransportPhotonPackages(Eint level, Eint finest_level, ListOfPhotonsToMove **PhotonsToMove,
                             Eint GridNum, grid **Grids0, Eint nGrids0, grid *ParentGrid,
                             grid *CurrentGrid);

Eint ElectronFractionEstimate(Real dt);
Eint RadiationPresent(void) {
  return HasRadiation;
}
void SetRadiation(char value) {
  HasRadiation = value;
  if (value) {
    RTFieldsDirty = TRUE;
  }
}
Eint ReturnRTFieldsDirty(void) const {
  return RTFieldsDirty;
}
void MarkRTFieldsDirty(void) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
  RTFieldsDirty = TRUE;
}
Eint ReturnKdissH2IDirty(void) const {
  return kdissH2IDirty;
}
void MarkKdissH2IDirty(void) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
  kdissH2IDirty = TRUE;
}
Eint GetRTGridFlatID(void) const {
  return RTGridFlatID;
}
void SetRTGridFlatID(Eint id) {
  RTGridFlatID = id;
}
static Eint EvolvePhotonsUnifiedLocal(HierarchyEntry **Grids[], Eint *nGrids, grid **Grids0,
                                      Eint nGrids0, Eint &nmerges_out);

void InitializePhotonPackages(void);
void ResetPhotonPackagePointer(void);
Eint MoveFinishedPhotonsBack(void);

Real ReturnTotalNumberOfRaySegments(Eint RaySegNum) {
  Real result = 0.0;
  Eint i, j, k, index;
  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      index = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++)
        result += BaryonField[RaySegNum][index];
    }  // loop over grid
  return result;
}

/************************************************************************
   FUNCTIONS FOR DEBUGGING PHOTON COUNTS
************************************************************************/
Eint ErrorCheckSource(void);
Eint ErrorCheckPhotonNumber(Eint level);
Eint ReturnFinishedPhotonCount(void);
Eint ReturnRealPhotonCount(void);
/************************************************************************
   END -- DEBUG FUNCTIONS
************************************************************************/

Eint CountPhotonNumber(void);

Eint CountRadiationCells(void) {
  if (MyProcessorNumber != ProcessorNumber)
    return 0;

  if (!HasRadiation && !RTFieldsDirty)
    return 0;

  Eint i, dim, ncells, size = 1;

  ncells = 0;

  Eint kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
  if (IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                      kphHMNum, kdissH2IINum) == FAIL) {
    enzo::print(stdout, "Error in grid->IdentifyRadiativeTransferFields.\n");
    return 0;
  }

  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];
  for (i = 0; i < size; i++)
    if (BaryonField[kphHINum][i] > 1)
      ncells++;

  return ncells;
}

Real Max_kph(Eint &ncells) {
  if (MyProcessorNumber != ProcessorNumber)
    return 0;

  Eint i, dim, size = 1;
  Real max_kph = 0;

  ncells = 0;

  Eint kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
  if (IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                      kphHMNum, kdissH2IINum) == FAIL) {
    enzo::print(stdout, "Error in grid->IdentifyRadiativeTransferFields.\n");
    return 0;
  }

  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];
  for (i = 0; i < size; i++) {
    if (BaryonField[kphHINum][i] > 0)
      ncells++;
    max_kph = enzo::max(max_kph, BaryonField[kphHINum][i]);
  }

  return max_kph;
};

Real Min_kph(Eint &ncells) {
  if (MyProcessorNumber != ProcessorNumber)
    return 0;

  Eint i, dim, size = 1;
  Real min_kph = 1e20;

  ncells = 0;

  Eint kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
  if (IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                      kphHMNum, kdissH2IINum) == FAIL) {
    enzo::print(stdout, "Error in grid->IdentifyRadiativeTransferFields.\n");
    return 0;
  }

  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];
  for (i = 0; i < size; i++) {
    if (BaryonField[kphHINum][i] > 0) {
      ncells++;
      min_kph = enzo::min(min_kph, BaryonField[kphHINum][i]);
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

Eint DetectIonizationFrontApprox(Real TemperatureUnits);

/* Merge any paused photons that have been stopped at the merging
   radius */

Eint MergePausedPhotonPackages(void);

/* Regrid a paused photon into its new spherical (HEALPix) grid
   point in preparation for merging. */

Eint RegridPausedPhotonPackage(PhotonPackageEntry **PP, grid *ParentGrid, grid **MoveToGrid,
                               Eint &DeltaLevel, Eint &DeleteMe, const Real *DomainWidth,
                               const Real LightSpeed);

/* Trace a line thorugh the grid */

Eint TraceRay(Eint NumberOfSegments, FLOAT r, FLOAT x, FLOAT y, FLOAT z, FLOAT ux, FLOAT uy,
              FLOAT uz, FLOAT dr[], long cindex[], Eint ci[], Eint cj[], Eint ck[]);

/* Walk Photon Package one by one */

Eint WalkPhotonPackage(PhotonPackageEntry **PP, grid **MoveToGrid, grid *ParentGrid,
                       grid *CurrentGrid, grid **Grids0, Eint nGrids0, Eint &DeleteMe,
                       Eint &PauseMe, Eint &DeltaLevel, Real LightCrossingTime, Real LightSpeed,
                       Eint level, Real MinimumPhotonFlux);

Eint FindPhotonNewGrid(Eint cindex, FLOAT *r, double *u, Eint *g, PhotonPackageEntry *&PP,
                       grid *&MoveToGrid, Eint &DeltaLevel, const Real *DomainWidth, Eint &DeleteMe,
                       grid *ParentGrid);

Eint PhotonPeriodicBoundary(Eint &cindex, FLOAT *r, Eint *g, FLOAT *s, PhotonPackageEntry *&PP,
                            grid *&MoveToGrid, const Real *DomainWidth, Eint &DeleteMe);

/* Create PhotonPackages for a given radiation sources   */

Eint Shine(RadiationSourceEntry *RadiationSource);

/* PhotonTest: Initialize grid allowing for up to ten sources  */

#define MAX_SPHERES 10
Eint PhotonTestInitializeGrid(
    Eint NumberOfSpheres, Real SphereRadius[MAX_SPHERES], Real SphereCoreRadius[MAX_SPHERES],
    Real SphereDensity[MAX_SPHERES], Real SphereTemperature[MAX_SPHERES],
    FLOAT SpherePosition[MAX_SPHERES][MAX_DIMENSION],
    Real SphereVelocity[MAX_SPHERES][MAX_DIMENSION], Real SphereFracKeplarianRot[MAX_SPHERES],
    Real SphereTurbulence[MAX_SPHERES], Real SphereCutOff[MAX_SPHERES],
    Real SphereAng1[MAX_SPHERES], Real SphereAng2[MAX_SPHERES], Eint SphereNumShells[MAX_SPHERES],
    Eint SphereType[MAX_SPHERES], Eint SphereConstantPressure[MAX_SPHERES],
    Eint SphereSmoothSurface[MAX_SPHERES], Real SphereSmoothRadius[MAX_SPHERES],
    Real SphereHII[MAX_SPHERES], Real SphereHeII[MAX_SPHERES], Real SphereHeIII[MAX_SPHERES],
    Real SphereH2I[MAX_SPHERES], Eint SphereUseParticles, Real UniformVelocity[MAX_DIMENSION],
    Eint SphereUseColour, Real InitialTemperature, Eint level, Real PhotonTestInitialFractionHII,
    Real PhotonTestInitialFractionHeII, Real PhotonTestInitialFractionHeIII,
    Real PhotonTestInitialFractionHM, Real PhotonTestInitialFractionH2I,
    Real PhotonTestInitialFractionH2II, Eint RefineByOpticalDepth, Eint TotalRefinement,
    char *DensityFilename, char *HIIFractionFilename, char *HeIIFractionFilename,
    char *HeIIIFractionFilename, char *TemperatureFilename);

Eint TestRadiatingStarParticleInitializeGrid(Real TestStarParticleStarMass, Real *Initialdt,
                                             FLOAT TestStarParticleStarVelocity[],
                                             FLOAT TestStarParticleStarPosition[],
                                             Real TestStarParticleDensity,
                                             Real TestStarParticleEnergy,
                                             Real TestStarParticleVelocity[]);

/************************************************************************/

Eint StarParticlesToRadSources(FLOAT Time, double ConversionFactor);
Eint ConvertToCellCenteredRadiation(void);

Eint ReassignSuperSources(void);

Eint CorrectRadiationIncompleteness(void);
Eint FinalizeRadiationFields(void);

//***********************************************************************
// Routines for coupling to FLD solver

Eint DeleteEmissivity(void);
Eint CreateEmissivityLW(Star *AllStars, FLOAT TimeFLD, Real dtFLD);
Eint AddRadiationImpulse(Eint field, double Luminosity, double sigma, FLOAT BirthTime, FLOAT *pos);
