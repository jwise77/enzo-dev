
/* Grid methods used in Analyze routines. */

#ifndef MAX_PROFILES
#define MAX_PROFILES 200
#endif

int AddToRadialProfile(FLOAT SpherePosition[MAX_DIMENSION], Real SphereRadius,
                       FLOAT MeanVelocity[MAX_DIMENSION][3], int NumberOfBins,
                       FLOAT ProfileRadius[], FLOAT ProfileValue[][MAX_PROFILES],
                       FLOAT ProfileWeight[][MAX_PROFILES], const char *ProfileName[MAX_PROFILES],
                       AnalyzeClusterParameters *parameters);

int AddToDiskProfile(FLOAT SpherePosition[MAX_DIMENSION], Real SphereRadius,
                     FLOAT MeanVelocity[MAX_DIMENSION][3], int NumberOfBins, FLOAT ProfileRadius[],
                     FLOAT ProfileValue[][MAX_PROFILES], FLOAT ProfileWeight[][MAX_PROFILES],
                     const char *ProfileName[MAX_PROFILES], AnalyzeClusterParameters *parameters,
                     Real *DiskVector, FLOAT *DiskImage[], int DiskImageSize, Real DiskRadius);

int AddToVerticalProfile(FLOAT SpherePosition[MAX_DIMENSION], Real SphereRadius,
                         FLOAT MeanVelocity[MAX_DIMENSION][3], int NumberOfBins,
                         FLOAT ProfileRadius[], FLOAT ProfileValue[][MAX_PROFILES],
                         FLOAT ProfileWeight[][MAX_PROFILES], const char *ProfileName[MAX_PROFILES],
                         AnalyzeClusterParameters *parameters, Real *DiskVector);

int FindMinimumCoolingTime(FLOAT Position[MAX_DIMENSION], Real *MinCoolingTime);

int FindMaximumBaryonDensity(FLOAT Position[MAX_DIMENSION], Real *MaxDensity);

int FindMeanVelocityAndCenter(FLOAT SphereCenter[MAX_DIMENSION], Real SphereRadius,
                              FLOAT NewCenter[MAX_DIMENSION], FLOAT &NewCenterWeight,
                              FLOAT MeanVelocity[MAX_DIMENSION][3],
                              FLOAT MeanVelocityWeight[MAX_DIMENSION][3]);

int CollectParticleInfo(FLOAT SphereCenter[MAX_DIMENSION], Real SphereRadius, int *ParticleCount,
                        Real *ParticleRadius, Real *ParticleDensity, Real *ParticleVolume);

/* For use with ENZOTOJAD converter. */

#ifdef AMRWRITER
int WriteGridJADFormat(IObase *filehandle, Real TopGridWidth, int level, int GridID, int Resolution,
                       int FinestLevel);
#endif /* AMRWRITER */

/* For use with FindClusterInitialExtent. */

int FindParticlesWithinSphere(FLOAT SphereCenter[], Real SphereRadius, int *ParticlesFound,
                              int *ParticleNumberList);

int FindMatchingParticles(int ParticlesFound, int *ParticleNumberList, FLOAT LeftEdge[],
                          FLOAT RightEdge[], FILE *fptr);

/* For use with FindDensityPeaks. */

int FindDensityPeaks(int NumberOfPeaks, int &NumberOfPeaksFound, FLOAT *PeakPosition[MAX_DIMENSION],
                     Real *PeakValue, Real PeakSeparation, Real MinOverdensity, int PeakField);

/* For use with OutputStarParticles. */

int DumpGridData(FLOAT RegionLeft[], FLOAT RegionRight[], FILE *gridfptr, FILE *dmfptr,
                 FILE *starfptr);

/* For use with FindHighResolutionRegions. */

int ReturnParticleIndexList(int *ParticlesFound, int *ParticleNumberList, FILE *fptr,
                            Real CutoffDensity);

/* For use with EnzoGlobalStatistics. */

int ComputeGlobalStatistics(FLOAT RegionLeft[], FLOAT RegionRight[], int NumberOfTempBins,
                            Real *TempBinEdge, double *TempBinInfo, int NumberOfDensityBins,
                            Real DensBinStart, Real DensBinEnd, double *TempDensInfo,
                            int NumberOfMetalBins, Real MetalBinStart, Real MetalBinEnd,
                            double *MetalInfo, Real *MeanMetalInfo, int NumberOfTempGridBins,
                            Real TempGridBinStart, Real TempGridBinEnd, Real *TempDensGrid,
                            Real LowerDensityCutoff);

/* Evaluates the field values at a specified point */

int EvaluateAtAPoint(Real Position[], Real Values[]);
