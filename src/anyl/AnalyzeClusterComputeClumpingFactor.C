/***********************************************************************
/
/  COMPUTES THE CLUMPING FACTOR (TO COMPARE WITH BEN MATHIESON)
/
/  written by: Greg Bryan
/  date:       March, 2000
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "../enzo/macros_and_parameters.h"
#include "../enzo/typedefs.h"
#include "../enzo/global_data.h"
#include "../enzo/Fluxes.h"
#include "../enzo/GridList.h"
#include "../enzo/ExternalBoundary.h"
#include "../enzo/Grid.h"
#include "../enzo/Hierarchy.h"
#include "../enzo/LevelHierarchy.h"
#include "../enzo/TopGridData.h"
#include "../enzo/CosmologyParameters.h"

/* function prototypes */

void QuickSortAndDragFloat(Real List[], int left, int right, int NumberToDrag, Real *DragList[]);

#define NUMBER_OF_BINS 18

/*
 * Computes radial gas clumping factor profiles in spherical overdensity shells.
 *
 * Purpose:
 *   Measures the gas clumping factor C = <rho^2> / <rho>^2 as a function of
 *   enclosed overdensity delta (matching Mathieson et al. cluster diagnostics)
 *   and writes the radial profile and r_500 mean clumping to <Name>.ClumpingFactor.
 *
 * Physics & Units:
 *   Radii and volumes are in code length units. Gas cells carry positive
 *   ParticleDensity while collisionless particles carry negative values so
 *   total enclosed mass sums |ParticleDensity * ParticleVolume|. For comoving
 *   runs, the mean-to-critical density ratio Omega_m(z) / E^2(z) converts code
 *   overdensity to critical-density overdensity delta across NUMBER_OF_BINS (18)
 *   logarithmic thresholds delta_j = 10^(4.3 - 0.2*j).
 *
 * Algorithm:
 *   Step 1: Allocate particle/cell radial sample buffers.
 *   Step 2: Traverse hierarchy levels and collect gas cells and DM particles.
 *   Step 3: Sort collected samples radially outward via quicksort.
 *   Step 4: Compute cosmological mean-to-critical density ratio at output time.
 *   Step 5: Bin gas clumping moments across logarithmic overdensity thresholds.
 *   Step 6: Compute shell-averaged clumping factors and write profile output.
 *
 * Residency:
 *   Executes on the analysis hierarchy where LevelArray grids reside locally;
 *   the caller writes <Name>.ClumpingFactor directly from the collected arrays.
 */
int AnalyzeClusterComputeClumpingFactor(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
                                        int NumberOfGridPoints, int NumberOfParticles,
                                        FLOAT SphereCenter[], Real SphereRadius, char *Name) {
  /* Declarations */

  int i, j, level;
  char ClumpingName[MAX_LINE_LENGTH];
  const Real pi = 3.14159;

  if (ComovingCoordinates != 1) {
    InitialRedshift = 0;
    //FinalRedshift = 0;
    HubbleConstantNow = 0.7;
    OmegaMatterNow = 0.3;
    OmegaLambdaNow = 0.7;
    //    float ComovingBoxSize = 1;
    //    float MaxExpansionRate = 1;
  }

  /* Step 1: Allocate particle/cell radial sample buffers. */

  Real *ParticleRadius, *ParticleDensity, *ParticleVolume;
  int TotalNumber = NumberOfGridPoints + NumberOfParticles;

  ParticleRadius = new Real[TotalNumber];
  ParticleDensity = new Real[TotalNumber];
  ParticleVolume = new Real[TotalNumber];
  if (ParticleVolume == NULL) {
    enzo::print(stderr, "malloc problem (out of memory?)\n");
    return FAIL;
  }

  /* Step 2: Traverse hierarchy levels and collect gas cells and DM particles. */

  LevelHierarchyEntry *Temp;
  int ParticleCount = 0;
  if (debug)
    enzo::print("->computing special clumping factor\n");
  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    Temp = LevelArray[level];
    while (Temp != NULL) {
      if (Temp->GridData->CollectParticleInfo(SphereCenter, SphereRadius, &ParticleCount,
                                              ParticleRadius, ParticleDensity,
                                              ParticleVolume) == FAIL) {
        enzo::print(stderr, "Error in grid->AnalyzeClusterCollectParticleInfo\n");
        return FAIL;
      }
      Temp = Temp->NextGridThisLevel;
    }
  }

  if (debug)
    enzo::print("TotalNumberOfParticles = {} ParticleCount = {}\n", TotalNumber, ParticleCount);

  /* Step 3: Sort collected samples radially outward via quicksort. */

  Real *DragList[2];
  DragList[0] = ParticleDensity;
  DragList[1] = ParticleVolume;
  QuickSortAndDragFloat(ParticleRadius, 0, TotalNumber - 1, 2, DragList);

  /* Step 4: Compute cosmological mean-to-critical density ratio at output time. */

  FLOAT a = 1, dadt, CurrentRedshift = 0;
  Real OmegaCurvatureNow = 0.0, Esquared, MeanToCriticalDensityRatio = 1;

  if (ComovingCoordinates) {
    if (CosmologyComputeExpansionFactor(LevelArray[0]->GridData->ReturnTime(), &a, &dadt) == FAIL) {
      enzo::print(stderr, "Error in ComputeExpansionFactor.\n");
      return FAIL;
    }

    CurrentRedshift = (1.0 + InitialRedshift) / a - 1.0;

    OmegaCurvatureNow = 1.0 - OmegaMatterNow - OmegaLambdaNow;
    Esquared = OmegaMatterNow * pow(1.0 + CurrentRedshift, 3) +
               OmegaCurvatureNow * pow(1.0 + CurrentRedshift, 2) + OmegaLambdaNow;
    MeanToCriticalDensityRatio = OmegaMatterNow * pow(1.0 + CurrentRedshift, 3) / Esquared;
  }

  /* Step 5: Bin gas clumping moments across logarithmic overdensity thresholds. */

  Real BinDelta[NUMBER_OF_BINS], BinRadius[NUMBER_OF_BINS], BinDensity[NUMBER_OF_BINS],
      BinDensity2[NUMBER_OF_BINS], BinVolume[NUMBER_OF_BINS];
  int BinNumber[NUMBER_OF_BINS];
  for (j = 0; j < NUMBER_OF_BINS; j++) {
    BinDelta[j] = pow(10.0, 4.3 - Real(j) * 0.2);
    BinNumber[j] = 0;
    BinDensity[j] = BinDensity2[j] = BinVolume[j] = 0.0;
  }

  Real Mass = 0, Volume, delta;
  j = 0;
  for (i = 0; i < TotalNumber; i++) {
    /* Compute delta: the mean density interior to the point divided by
       the critical density. Mass and volume are in code units, so their
       ratio is the density relative to the mean density. */

    Mass += fabs(ParticleDensity[i] * ParticleVolume[i]);
    Volume = 4.0 / 3.0 * pi * pow(ParticleRadius[i], 3);
    delta = Mass / Volume * MeanToCriticalDensityRatio;
    while (j < NUMBER_OF_BINS && delta < BinDelta[j])
      BinRadius[j++] = ParticleRadius[enzo::max(i - 1, 0)];
    if (j >= NUMBER_OF_BINS)
      break;

    /* if the particle is a gas paraticle (i.e. mass is positive), then
       collect information in this delta bin. */

    if (ParticleDensity[i] > 0) {
      BinNumber[j]++;
      BinDensity[j] += ParticleDensity[i] * ParticleVolume[i];
      BinDensity2[j] += ParticleDensity[i] * ParticleDensity[i] * ParticleVolume[i];
      BinVolume[j] += ParticleVolume[i];
    }
  }

  /* Step 6: Compute shell-averaged clumping factors and write profile output. */

  enzo::copy_str(ClumpingName, Name);
  enzo::append_str(ClumpingName, ".ClumpingFactor");
  FILE *fptr = fopen(ClumpingName, "w");
  Real VolumeShell, Clump, MeanClump = 0, TotalMass = 0;
  enzo::print(
      fptr,
      "# bin #   radius    delta    density  density^2  volume1  volume2  f_clump  # points\n");
  for (j = 0; j < NUMBER_OF_BINS; j++)
    if (BinNumber[j] > 0) {
      VolumeShell = 4.0 / 3.0 * pi * pow(BinRadius[j], 3);
      if (j > 0)
        VolumeShell -= 4.0 / 3.0 * pi * pow(BinRadius[j - 1], 3);
      Mass = BinDensity[j];
      BinDensity[j] /= VolumeShell;
      BinDensity2[j] /= VolumeShell;
      Clump = BinDensity2[j] / (BinDensity[j] * BinDensity[j]);
      if (BinDelta[j] > 500) {
        MeanClump += Clump * Mass;
        TotalMass += Mass;
      }
      enzo::print(fptr, "{} {:g} {:g} {:g} {:g} {:g} {:g} {:g} {}\n", j, BinRadius[j], BinDelta[j],
                  BinDensity[j] * MeanToCriticalDensityRatio,
                  BinDensity2[j] * pow(MeanToCriticalDensityRatio, 2), BinVolume[j], VolumeShell,
                  Clump, BinNumber[j]);
    }
  MeanClump = MeanClump / TotalMass;
  enzo::print(fptr, "# mean clumping within r500 = {:g}\n", MeanClump);
  fclose(fptr);

  return SUCCESS;
}
