
/* Grid methods used in Analyze routines. */

Eint AddToRadialProfile(Real SpherePosition[MAX_DIMENSION], Real SphereRadius,
                        Real MeanVelocity[MAX_DIMENSION][3], Eint NumberOfBins,
                        Real ProfileRadius[], Real ProfileValue[][MAX_PROFILES],
                        Real ProfileWeight[][MAX_PROFILES], char *ProfileName[MAX_PROFILES],
                        AnalyzeClusterParameters *parameters);

Eint AddToDiskProfile(Real SpherePosition[MAX_DIMENSION], Real SphereRadius,
                      Real MeanVelocity[MAX_DIMENSION][3], Eint NumberOfBins, Real ProfileRadius[],
                      Real ProfileValue[][MAX_PROFILES], Real ProfileWeight[][MAX_PROFILES],
                      char *ProfileName[MAX_PROFILES], AnalyzeClusterParameters *parameters,
                      Real *DiskVector, Real *DiskImage[], Eint DiskImageSize, Real DiskRadius);

Eint FindMaximumBaryonDensity(Real Position[MAX_DIMENSION], Real *MaxDensity);

Eint FindMeanVelocity(Real SphereCenter[MAX_DIMENSION], Real SphereRadius,
                      Real MeanVelocity[MAX_DIMENSION][3],
                      Real MeanVelocityWeight[MAX_DIMENSION][3]);

Eint CollectParticleInfo(Real SphereCenter[MAX_DIMENSION], Real SphereRadius, Eint *ParticleCount,
                         Real *ParticleRadius, Real *ParticleDensity, Real *ParticleVolume);

/* For use with ENZOTOJAD converter. */

#ifdef AMRWRITER
Eint WriteGridJADFormat(IObase *filehandle, Real TopGridWidth, Eint level, Eint GridID,
                        Eint Resolution, Eint FinestLevel);
#endif /* AMRWRITER */

/* For use with FindClusterInitialExtent. */

Eint FindParticlesWithinSphere(Real SphereCenter[], Real SphereRadius, Eint *ParticlesFound,
                               Eint *ParticleNumberList);

Eint FindMatchingParticles(Eint ParticlesFound, Eint *ParticleNumberList, Real LeftEdge[],
                           Real RightEdge[], FILE *fptr);

/* For use with FindDensityPeaks. */

Eint FindDensityPeaks(Eint NumberOfPeaks, Eint &NumberOfPeaksFound,
                      Real *PeakPosition[MAX_DIMENSION], Real *PeakValue, Real PeakSeparation,
                      Real MinOverdensity, Eint PeakField);

/* For use with OutputStarParticles. */

Eint DumpGridData(FILE *gridfptr, FILE *dmfptr, FILE *starfptr);

/* For use with FindHighResolutionRegions. */

Eint ReturnParticleIndexList(Eint *ParticlesFound, Eint *ParticleNumberList, FILE *fptr);

/* For use with EnzoGlobalStatistics. */

Eint ComputeGlobalStatistics(Real RegionLeft[], Real RegionRight[], Eint NumberOfTempBins,
                             Real *TempBinEdge, double *TempBinInfo, Eint NumberOfDensityBins,
                             Real DensBinStart, Real DensBinEnd, double *TempDensInfo);
