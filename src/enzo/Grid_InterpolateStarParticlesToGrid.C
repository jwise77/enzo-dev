/***********************************************************************
/
/  GRID CLASS (GRID STAR PARTICLES ONTO THE MESH)
/
/  written by: Ji-hoon Kim
/  date:       January, 2010
/  modified1:  

/  PURPOSE: Make gridded outputs for (traditional) star particles 
/           (type = PARTICLE_TYPE_STAR)
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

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
#include "fortran.def"
#include "CosmologyParameters.h"
#include "phys_constants.h"

/* function prototypes */

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);
Eint FindField(Eint field, Eint farray[], Eint numfields);

Eint grid::InterpolateStarParticlesToGrid(Eint NumberOfSPFields) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  if (NumberOfBaryonFields == 0 || OutputGriddedStarParticle <= 0)
    return SUCCESS;

  /* initialize */

  Eint dim, i, size, field;
  Eint xindex, yindex, zindex, index;
  Eint StarDensNum, FormingStarDensNum, SFRDensNum, CreationTimeNum;
  Eint ActiveDim[MAX_DIMENSION];
  Eint NumberOfStarParticlesInGrid = 0;
  double xv1 = 0.0, xv2 = 0.0, minitial = 0.0, mform = 0.0;
  Real CellWidthTemp = Real(CellWidth[0][0]);
  FLOAT dtForSFR;

  /* Set the units. */

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }

  dtForSFR = StarMakerMinimumDynamicalTime * yr_s / TimeUnits;  // = 1.35e-5 in code unit

  /* Compute size (in floats) of the current grid. */

  size = 1;
  for (dim = 0; dim < GridRank; dim++) {
    ActiveDim[dim] = GridEndIndex[dim] - GridStartIndex[dim] + 1;
    size *= ActiveDim[dim];
  }

  /* Assign field numbers (0-4 is left out because it is used in Grid_InterpolateParticlesToGrid) */

#define NumberOfInterpolatedFieldsForDM 10

  StarDensNum = NumberOfInterpolatedFieldsForDM;
  FormingStarDensNum = NumberOfInterpolatedFieldsForDM + 1;
  SFRDensNum = NumberOfInterpolatedFieldsForDM + 2;
  CreationTimeNum = NumberOfInterpolatedFieldsForDM + 3;

  /* Set up empty fields */

  if (MyProcessorNumber == ProcessorNumber)
    for (field = NumberOfInterpolatedFieldsForDM;
         field < NumberOfInterpolatedFieldsForDM + NumberOfSPFields; field++) {
      InterpolatedField[field] = new Real[size];
      if (field == CreationTimeNum)
        for (i = 0; i < size; i++)
          InterpolatedField[field][i] = 0.0;
      else
        for (i = 0; i < size; i++)
          InterpolatedField[field][i] = 1.0e-10;
    }

  if (NumberOfParticles == 0)
    return SUCCESS;

  /* ------------------------------------------------------------------- */
  /*                       NOW GRID STAR PARTICLES                       */
  /* ------------------------------------------------------------------- */

  if (NumberOfParticles > 0) {
    for (i = 0; i < NumberOfParticles; i++) {
#define PARTICLE_IN_GRID_CHECK

#ifdef PARTICLE_IN_GRID_CHECK

      xindex = (Eint)((ParticlePosition[0][i] - CellLeftEdge[0][0]) / CellWidthTemp);
      yindex = (Eint)((ParticlePosition[1][i] - CellLeftEdge[1][0]) / CellWidthTemp);
      zindex = (Eint)((ParticlePosition[2][i] - CellLeftEdge[2][0]) / CellWidthTemp);

      if (xindex < 0 || xindex > GridDimension[0] || yindex < 0 || yindex > GridDimension[1] ||
          zindex < 0 || zindex > GridDimension[2])
        enzo::print(stdout, "particle out of grid (C level); xind, yind, zind = {}, {}, {}\n",
                    xindex, yindex, zindex);
#endif

      /* Now store particle info */

      if (ParticleType[i] == PARTICLE_TYPE_STAR) {
        NumberOfStarParticlesInGrid++;

        // now different [xyz]index
        xindex = (Eint)((ParticlePosition[0][i] - GridLeftEdge[0]) / CellWidthTemp);
        yindex = (Eint)((ParticlePosition[1][i] - GridLeftEdge[1]) / CellWidthTemp);
        zindex = (Eint)((ParticlePosition[2][i] - GridLeftEdge[2]) / CellWidthTemp);

        index = xindex + ActiveDim[0] * (yindex + ActiveDim[1] * zindex);

        // (10) star particle density (in code density unit)
        InterpolatedField[StarDensNum][index] += ParticleMass[i];

        if (OutputGriddedStarParticle > 1) {
          xv1 = (Time - ParticleAttribute[0][i]) / ParticleAttribute[1][i];
          xv2 = (Time + dtForSFR - ParticleAttribute[0][i]) / ParticleAttribute[1][i];

          /* For actively star-forming particles ( active if (t-t_cr)/t_dyn <= 12 ).
	     This assumes a particular star formation criteria in star_maker7.src */

          if (xv1 <= 12.0) {
            minitial = ParticleMass[i] /
                       (1.0 - StarMassEjectionFraction * (1.0 - (1.0 + xv1) * exp(-xv1)));
            mform = minitial * ((1.0 + xv1) * exp(-xv1) - (1.0 + xv2) * exp(-xv2));
            mform = enzo::max(enzo::min(mform, ParticleMass[i]), 0.0);

            // (11) forming stellar mass density (in code density unit)
            InterpolatedField[FormingStarDensNum][index] +=
                (Real)((1.0 - StarMassEjectionFraction) * mform);

            // (12) SFR density in current timestep 'dtFixed'
            InterpolatedField[SFRDensNum][index] +=
                (Real)((1.0 - StarMassEjectionFraction) * mform);
          }

          // (13) average creation time
          InterpolatedField[CreationTimeNum][index] += ParticleAttribute[0][i];
        }

      }  //if PARTICLE_TYPE_STAR

    }  //ENDFOR i in NumberOfParticles

    /* Divide certain fields to get the correct value */

    if (OutputGriddedStarParticle > 1 && NumberOfStarParticlesInGrid > 0)
      for (i = 0; i < size; i++) {
        // (12) SFR density (code density unit  ->  Ms/yr/kpc^3)
        InterpolatedField[SFRDensNum][i] *=
            DensityUnits / SolarMass * pow(kpc_cm, 3) / (dtForSFR * TimeUnits / yr_s);

        // (13) (in code time unit)
        InterpolatedField[CreationTimeNum][i] /= NumberOfStarParticlesInGrid;
      }

  }  //NumberOfParticles > 0

  //    printf("Time = %g, dtForSFR = %g, xv1 = %g, xv2 = %g, minitial = %g, mform = %g, ParticleAttribute[0][i-1] = %g\n",
  //	   Time, dtForSFR, xv1, xv2, minitial, mform, ParticleAttribute[0][i-1]);

  return SUCCESS;
}
