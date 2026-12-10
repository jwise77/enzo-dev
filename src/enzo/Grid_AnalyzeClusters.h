
/* Grid methods used in Analyze routines. */

  int AddToRadialProfile(Real SpherePosition[MAX_DIMENSION], 
			 Real SphereRadius,
			 Real MeanVelocity[MAX_DIMENSION][3],
			 int NumberOfBins, 
			 Real ProfileRadius[], 
			 Real ProfileValue[][MAX_PROFILES],
			 Real ProfileWeight[][MAX_PROFILES],
			 char *ProfileName[MAX_PROFILES],
			 AnalyzeClusterParameters *parameters);

  int AddToDiskProfile(Real SpherePosition[MAX_DIMENSION], 
		       Real SphereRadius,
		       Real MeanVelocity[MAX_DIMENSION][3],
		       int NumberOfBins, 
		       Real ProfileRadius[], 
		       Real ProfileValue[][MAX_PROFILES],
		       Real ProfileWeight[][MAX_PROFILES],
		       char *ProfileName[MAX_PROFILES],
		       AnalyzeClusterParameters *parameters,
		       Real *DiskVector, Real *DiskImage[],
		       int DiskImageSize, Real DiskRadius);


  int FindMaximumBaryonDensity(Real Position[MAX_DIMENSION],
				   Real *MaxDensity);

  int FindMeanVelocity(Real SphereCenter[MAX_DIMENSION], 
		       Real SphereRadius,
		       Real MeanVelocity[MAX_DIMENSION][3],
		       Real MeanVelocityWeight[MAX_DIMENSION][3]);

  int CollectParticleInfo(Real SphereCenter[MAX_DIMENSION],
			  Real SphereRadius, int *ParticleCount,
			  Real *ParticleRadius, Real *ParticleDensity,
			  Real *ParticleVolume);

  /* For use with ENZOTOJAD converter. */

#ifdef AMRWRITER
  int WriteGridJADFormat(IObase *filehandle, Real TopGridWidth, int level,
			 int GridID, int Resolution, int FinestLevel);
#endif /* AMRWRITER */

  /* For use with FindClusterInitialExtent. */

  int FindParticlesWithinSphere(Real SphereCenter[], Real SphereRadius, 
				int *ParticlesFound, int *ParticleNumberList);

  int FindMatchingParticles(int ParticlesFound, int *ParticleNumberList,
			    Real LeftEdge[], Real RightEdge[], FILE *fptr);

  /* For use with FindDensityPeaks. */

  int FindDensityPeaks(int NumberOfPeaks, int &NumberOfPeaksFound,
		       Real *PeakPosition[MAX_DIMENSION], Real *PeakValue,
		       Real PeakSeparation, Real MinOverdensity,
		       int PeakField);

  /* For use with OutputStarParticles. */

  int DumpGridData(FILE *gridfptr, FILE *dmfptr, FILE *starfptr);

  /* For use with FindHighResolutionRegions. */

  int ReturnParticleIndexList(int *ParticlesFound, int *ParticleNumberList,
				  FILE *fptr);

  /* For use with EnzoGlobalStatistics. */

  int ComputeGlobalStatistics(Real RegionLeft[], Real RegionRight[],
	   int NumberOfTempBins, Real *TempBinEdge, double *TempBinInfo,
	   int NumberOfDensityBins, Real DensBinStart, Real DensBinEnd,
			      double *TempDensInfo);
