
/* Grid methods used in Analyze routines. */

#ifndef MAX_PROFILES
#define MAX_PROFILES 200
#endif

Eint AddToRadialProfile(FLOAT SpherePosition[MAX_DIMENSION], Real SphereRadius,
                        FLOAT MeanVelocity[MAX_DIMENSION][3], Eint NumberOfBins,
                        FLOAT ProfileRadius[], FLOAT ProfileValue[][MAX_PROFILES],
                        FLOAT ProfileWeight[][MAX_PROFILES], const char *ProfileName[MAX_PROFILES],
                        AnalyzeClusterParameters *parameters);

Eint AddToDiskProfile(FLOAT SpherePosition[MAX_DIMENSION], Real SphereRadius,
                      FLOAT MeanVelocity[MAX_DIMENSION][3], Eint NumberOfBins,
                      FLOAT ProfileRadius[], FLOAT ProfileValue[][MAX_PROFILES],
                      FLOAT ProfileWeight[][MAX_PROFILES], const char *ProfileName[MAX_PROFILES],
                      AnalyzeClusterParameters *parameters, Real *DiskVector, FLOAT *DiskImage[],
                      Eint DiskImageSize, Real DiskRadius);

Eint AddToVerticalProfile(FLOAT SpherePosition[MAX_DIMENSION], Real SphereRadius,
                          FLOAT MeanVelocity[MAX_DIMENSION][3], Eint NumberOfBins,
                          FLOAT ProfileRadius[], FLOAT ProfileValue[][MAX_PROFILES],
                          FLOAT ProfileWeight[][MAX_PROFILES],
                          const char *ProfileName[MAX_PROFILES],
                          AnalyzeClusterParameters *parameters, Real *DiskVector);

Eint FindMinimumCoolingTime(FLOAT Position[MAX_DIMENSION], Real *MinCoolingTime);

Eint FindMaximumBaryonDensity(FLOAT Position[MAX_DIMENSION], Real *MaxDensity);

Eint FindMeanVelocityAndCenter(FLOAT SphereCenter[MAX_DIMENSION], Real SphereRadius,
                               FLOAT NewCenter[MAX_DIMENSION], FLOAT &NewCenterWeight,
                               FLOAT MeanVelocity[MAX_DIMENSION][3],
                               FLOAT MeanVelocityWeight[MAX_DIMENSION][3]);

Eint CollectParticleInfo(FLOAT SphereCenter[MAX_DIMENSION], Real SphereRadius, Eint *ParticleCount,
                         Real *ParticleRadius, Real *ParticleDensity, Real *ParticleVolume);

/* For use with ENZOTOJAD converter. */

#ifdef AMRWRITER
Eint WriteGridJADFormat(IObase *filehandle, Real TopGridWidth, Eint level, Eint GridID,
                        Eint Resolution, Eint FinestLevel);
#endif /* AMRWRITER */

/* For use with FindClusterInitialExtent. */

Eint FindParticlesWithinSphere(FLOAT SphereCenter[], Real SphereRadius, Eint *ParticlesFound,
                               Eint *ParticleNumberList);

Eint FindMatchingParticles(Eint ParticlesFound, Eint *ParticleNumberList, FLOAT LeftEdge[],
                           FLOAT RightEdge[], FILE *fptr);

/* For use with FindDensityPeaks. */

Eint FindDensityPeaks(Eint NumberOfPeaks, Eint &NumberOfPeaksFound,
                      FLOAT *PeakPosition[MAX_DIMENSION], Real *PeakValue, Real PeakSeparation,
                      Real MinOverdensity, Eint PeakField);

/* For use with OutputStarParticles. */

Eint DumpGridData(FLOAT RegionLeft[], FLOAT RegionRight[], FILE *gridfptr, FILE *dmfptr,
                  FILE *starfptr);

/* For use with FindHighResolutionRegions. */

Eint ReturnParticleIndexList(Eint *ParticlesFound, Eint *ParticleNumberList, FILE *fptr,
                             Real CutoffDensity);

/* For use with EnzoGlobalStatistics. */

Eint ComputeGlobalStatistics(FLOAT RegionLeft[], FLOAT RegionRight[], Eint NumberOfTempBins,
                             Real *TempBinEdge, double *TempBinInfo, Eint NumberOfDensityBins,
                             Real DensBinStart, Real DensBinEnd, double *TempDensInfo,
                             Eint NumberOfMetalBins, Real MetalBinStart, Real MetalBinEnd,
                             double *MetalInfo, Real *MeanMetalInfo, Eint NumberOfTempGridBins,
                             Real TempGridBinStart, Real TempGridBinEnd, Real *TempDensGrid,
                             Real LowerDensityCutoff);

/* Evaluates the field values at a specified point */

Eint EvaluateAtAPoint(Real Position[], Real Values[]);
