/***********************************************************************
/
/  UPDATE THE RADIATION FIELD
/
/  written by: Greg Bryan
/  date:       October, 1999
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <math.h>

#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"

#include "phys_constants.h"

/* This parameter controls whether the cooling function recomputes
   the metal cooling rates.  It is reset by RadiationFieldUpdate. */

extern Eint RadiationFieldRecomputeMetalRates;

/* function prototypes */

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);
Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);

extern "C" void FORTRAN_NAME(calc_rad)(Eint *NFREQ, Real *FREQDEL, Real *AAA, Real *ANEW,
                                       Real *OMEGA0, Real *H, Real *DT1, Real *UTIM, Eint *NFREQT,
                                       Real *FREQTDEL, Real *TMIN, Real *JUSTBURN, Real *EUVSTAR,
                                       Real *EUVQUASAR, Real *SPSTAR1, Real *SPSTAR2, Real *INU,
                                       Real *INUG, Real *INUS, Real *INUQ, Real *JNU, Real *JNUG,
                                       Real *JNUS, Real *JNUQ, Real *DENSQ, Real *DSH2, Real *DSHE2,
                                       Real *DSHE3, Real *H1DEN, Real *HE1DEN, Real *HE2DEN,
                                       Real *SIGH, Real *SIGHE, Real *SIGHE2);
extern "C" void FORTRAN_NAME(calc_photo_rates)(
    Eint *NFREQ, Real *FREQDEL, Eint *iradshield, Real *aye, Real *SIGH, Real *SIGHE, Real *SIGHE2,
    Real *INUTOT, Real *PHTH, Real *PHTHE, Real *PHTHE2, Real *EXRY, Real *TXRY, Real *PHTLAMH,
    Real *PHTLAMHE, Real *PHTLAMHE2, Real *AVGSIGH, Real *AVGSIGHE, Real *AVGSIGHE2, Real *AVGSIGHP,
    Real *AVGSIGHEP, Real *AVGSIGHE2P, Real *utim, Real *uxyz, Real *urho, Real *uaye);

/* EvolveHierarchy function */

Eint RadiationFieldUpdate(LevelHierarchyEntry *LevelArray[], Eint level, TopGridData *MetaData) {
  Eint level1, i;

  /* Return if this does not concern us */
  if (!(RadiationFieldType >= 10 && RadiationFieldType <= 11 &&
        level <= RadiationFieldLevelRecompute) &&
      !(RadiationData.RadiationShield == TRUE && level <= RadiationFieldLevelRecompute))
    return SUCCESS;

  LCAPERF_START("RadiationFieldUpdate");

  /* Compute mean density signatures from this level (and all below
     if this is the level on which the radiation field is updated). */

  Eint BottomLevel = (level == RadiationFieldLevelRecompute) ? MAX_DEPTH_OF_HIERARCHY : level + 1;

  for (level1 = level; level1 < BottomLevel; level1++) {
    /* Clear signatures. */

    for (i = 0; i < RadiationData.NumberOfTemperatureBins; i++) {
      RadiationData.FreeFreeDensity[level1][i] = 0;
      RadiationData.HIIFreeBoundDensity[level1][i] = 0;
      RadiationData.HeIIFreeBoundDensity[level1][i] = 0;
      RadiationData.HeIIIFreeBoundDensity[level1][i] = 0;
    }
    RadiationData.HIMeanDensity[level1] = 0;
    RadiationData.HeIMeanDensity[level1] = 0;
    RadiationData.HeIIMeanDensity[level1] = 0;

    /* Loop over all grids and add signatures. */

    LevelHierarchyEntry *Temp = LevelArray[level1];
    while (Temp != NULL) {
      /* set the under_subgrid field */

      Temp->GridData->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD);
      if (level1 < MAX_DEPTH_OF_HIERARCHY - 1) {
        LevelHierarchyEntry *Temp2 = LevelArray[level1 + 1];
        while (Temp2 != NULL) {
          Temp->GridData->ZeroSolutionUnderSubgrid(Temp2->GridData, ZERO_UNDER_SUBGRID_FIELD);
          Temp2 = Temp2->NextGridThisLevel;
        }
      }

      /* compute densities */

      Temp->GridData->RadiationComputeDensities(level);

      /* Next grid on this level. */

      Temp = Temp->NextGridThisLevel;
    }
  }

  /* If this is not the level on which the field is updated, then return
     (if this is the bottom, then do the calc anyway) . */

  if (level < RadiationFieldLevelRecompute && LevelArray[level + 1] != NULL) {
    LCAPERF_STOP("RadiationFieldUpdate");
    return SUCCESS;
  }

  /* Compute the expansion factor at old and new times. */

  FLOAT a = 1, dadt;
  Real aaa = 1, aaanew = 1, DensityUnits = 1, LengthUnits = 1, afloat = 1, TemperatureUnits = 1,
       TimeUnits = 1, VelocityUnits = 1, aUnits = 1;

  FLOAT Time = LevelArray[level]->GridData->ReturnTime();
  Real dt = Time - RadiationData.TimeFieldLastUpdated;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  if (ComovingCoordinates) {
    aUnits = 1.0 / (1.0 + InitialRedshift);

    if (CosmologyComputeExpansionFactor(Time, &a, &dadt) == FAIL) {
      ENZO_FAIL("Error in CosmologyComputeExpansionFactors.\n");
    }
    aaanew = Real(a) * aUnits;

    if (CosmologyComputeExpansionFactor(Time - dt, &a, &dadt) == FAIL) {
      ENZO_FAIL("Error in CosmologyComputeExpansionFactors.\n");
    }
    aaa = Real(a) * aUnits;
    afloat = Real(a);
  }

  /* Sum up the density signatures over all the levels
     (also multiply of DensityUnits/mh to convert to particles/cm^3). */

  Real ToCGS = double(DensityUnits) / double(mh);

  /* Allocate a single buffer to store all of the data to be summed (this
     makes the parallel sum much easier). */

  Eint size = RadiationData.NumberOfTemperatureBins * 4 + 4;
  Real *buffer = new Real[size];

  Real *HIMeanDensitySum = buffer;
  Real *HeIMeanDensitySum = buffer + 1;
  Real *HeIIMeanDensitySum = buffer + 2;

  Real *FreeFreeSum = buffer + 3;
  Real *HIIFreeBoundSum = buffer + 3 + RadiationData.NumberOfTemperatureBins;
  Real *HeIIFreeBoundSum = buffer + 3 + RadiationData.NumberOfTemperatureBins * 2;
  Real *HeIIIFreeBoundSum = buffer + 3 + RadiationData.NumberOfTemperatureBins * 3;

  for (i = 0; i < size; i++)
    buffer[i] = 0;

  /* Sum up and convert from code units to cgs.  The FreeFree and FreeBound
     sums are n^2 so they are missing two factors of DensityUnits/mh. */

  for (level1 = 0; level1 < MAX_DEPTH_OF_HIERARCHY; level1++) {
    for (i = 0; i < RadiationData.NumberOfTemperatureBins; i++) {
      FreeFreeSum[i] += RadiationData.FreeFreeDensity[level1][i] * ToCGS * ToCGS;
      HIIFreeBoundSum[i] += RadiationData.HIIFreeBoundDensity[level1][i] * ToCGS * ToCGS;
      HeIIFreeBoundSum[i] += RadiationData.HeIIFreeBoundDensity[level1][i] * ToCGS * ToCGS;
      HeIIIFreeBoundSum[i] += RadiationData.HeIIIFreeBoundDensity[level1][i] * ToCGS * ToCGS;
    }
    *HIMeanDensitySum += RadiationData.HIMeanDensity[level1] * ToCGS;
    *HeIMeanDensitySum += RadiationData.HeIMeanDensity[level1] * ToCGS;
    *HeIIMeanDensitySum += RadiationData.HeIIMeanDensity[level1] * ToCGS;
  }

  /* Sum up over processors. */

  if (NumberOfProcessors > 1) {
#ifdef USE_MPI

    MPI_Datatype DataType = (sizeof(Real) == 4) ? MPI_FLOAT : MPI_DOUBLE;

    /* allocate a seperate buffer (include one increase spot for the
       integrated star formation) */

    Real *buffer1 = new Real[size];
    for (i = 0; i < size - 1; i++)
      buffer1[i] = buffer[i];
    buffer1[size - 1] = RadiationData.IntegratedStarFormation;

#ifdef MPI_INSTRUMENTATION
    double time1 = MPI_Wtime();
#endif /* MPI_INSTRUMENTATION */

    int Count = size;

    MPI_Allreduce(buffer1, buffer, Count, DataType, MPI_SUM, MPI_COMM_WORLD);

#ifdef MPI_INSTRUMENTATION
    double time2 = MPI_Wtime();
    GlobalCommunication += time2 - time1;
    CommunicationTime += time2 - time1;
#endif /* MPI_INSTRUMENTATION */

    RadiationData.IntegratedStarFormation = buffer[size - 1];
    delete[] buffer1;

#endif /* USE_MPI */
  }

  /* Compute the time-averaged density of new stars (thus we have the
     mean density of new stars, in code units, during the time since
     we last did the computation). */

  RadiationData.IntegratedStarFormation /= dt;

  /* Compute the new radiation field given the densities of HI, etc. */

  FORTRAN_NAME(calc_rad)(
      &RadiationData.NumberOfFrequencyBins, &RadiationData.FrequencyBinWidth, &aaa, &aaanew,
      &OmegaMatterNow, &HubbleConstantNow, &dt, &TimeUnits, &RadiationData.NumberOfTemperatureBins,
      &RadiationData.TemperatureBinWidth, &RadiationData.TemperatureBinMinimum,
      &RadiationData.IntegratedStarFormation, &StarEnergyToStellarUV, &StarEnergyToQuasarUV,
      RadiationData.StellarSpectrum, RadiationData.QuasarSpectrum, RadiationData.Spectrum[0],
      RadiationData.Spectrum[1], RadiationData.Spectrum[2], RadiationData.Spectrum[3],
      RadiationData.Emissivity[0], RadiationData.Emissivity[1], RadiationData.Emissivity[2],
      RadiationData.Emissivity[3], FreeFreeSum, HIIFreeBoundSum, HeIIFreeBoundSum,
      HeIIIFreeBoundSum, HIMeanDensitySum, HeIMeanDensitySum, HeIIMeanDensitySum,
      RadiationData.HICrossSection, RadiationData.HeICrossSection, RadiationData.HeIICrossSection);

  /* Given the field, compute the new radiation-dependant rates. */

  FORTRAN_NAME(calc_photo_rates)(
      &RadiationData.NumberOfFrequencyBins, &RadiationData.FrequencyBinWidth,
      &RadiationData.RadiationShield, &afloat, RadiationData.HICrossSection,
      RadiationData.HeICrossSection, RadiationData.HeIICrossSection, RadiationData.Spectrum[0],
      &RateData.k24, &RateData.k25, &RateData.k26, &RadiationData.ComptonXrayEnergyDensity,
      &RadiationData.ComptonXrayTemperature, &CoolData.piHI, &CoolData.piHeI, &CoolData.piHeII,
      &RadiationData.HIAveragePhotoionizationCrossSection,
      &RadiationData.HeIAveragePhotoionizationCrossSection,
      &RadiationData.HeIIAveragePhotoionizationCrossSection,
      &RadiationData.HIAveragePhotoHeatingCrossSection,
      &RadiationData.HeIAveragePhotoHeatingCrossSection,
      &RadiationData.HeIIAveragePhotoHeatingCrossSection, &TimeUnits, &LengthUnits, &DensityUnits,
      &aUnits);

  //  fprintf(stdout, "RadiationFieldUpdate: RadiationData.HIAPHCS = %e \n",
  //	  RadiationData.HIAveragePhotoHeatingCrossSection);

  /* Output spectrum. */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    FILE *fptr = fopen("RadiationField.out", "a");

    enzo::print(fptr,
                "# Redshift = {}   Time = {}    X-ray energy/temp = {:g} {:g}   Justburn = {:g}   "
                "Densities = {:g} {:g} {:g}\n",
                enzo::full_prec(1.0 / a - 1.0), enzo::full_prec(Time),
                RadiationData.ComptonXrayEnergyDensity, RadiationData.ComptonXrayTemperature,
                RadiationData.IntegratedStarFormation, *HIMeanDensitySum, *HeIMeanDensitySum,
                *HeIIMeanDensitySum);
    if (RadiationFieldType == 11)
      enzo::print(fptr, "# Averaged CrossSections = {:g} {:g} {:g}   {:g} {:g} {:g}\n",
                  RadiationData.HIAveragePhotoionizationCrossSection,
                  RadiationData.HeIAveragePhotoionizationCrossSection,
                  RadiationData.HeIIAveragePhotoionizationCrossSection,
                  RadiationData.HIAveragePhotoHeatingCrossSection,
                  RadiationData.HeIAveragePhotoHeatingCrossSection,
                  RadiationData.HeIIAveragePhotoHeatingCrossSection);
    for (i = 0; i < RadiationData.NumberOfFrequencyBins; i++)
      enzo::print(fptr, "{:g}   {:g} {:g} {:g} {:g}    {:g} {:g} {:g} {:g}\n",
                  enzo::pow(10, RadiationData.FrequencyBinWidth * i), RadiationData.Spectrum[0][i],
                  RadiationData.Spectrum[1][i], RadiationData.Spectrum[2][i],
                  RadiationData.Spectrum[3][i], RadiationData.Emissivity[0][i],
                  RadiationData.Emissivity[1][i], RadiationData.Emissivity[2][i],
                  RadiationData.Emissivity[3][i]);

    fclose(fptr);
  }

  /* Update the time since the field was last computed. */

  RadiationData.TimeFieldLastUpdated = Time;

  /* We have changed the radiation field, so signal the metal cooling routine
     to recompute it's rates. */

  if (RadiationData.IntegratedStarFormation > 0)

    RadiationFieldRecomputeMetalRates = TRUE;

  /* Clear star formation. */

  RadiationData.IntegratedStarFormation = 0;

  /* Clean up */

  delete[] buffer;

  LCAPERF_STOP("RadiationFieldUpdate");
  return SUCCESS;
}
