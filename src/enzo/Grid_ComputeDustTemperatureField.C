/***********************************************************************
/
/  GRID CLASS (COMPUTE THE TEMPERATURE FIELD)
/
/  written by: Greg Bryan
/  date:       April, 1995
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/
************************************************************************/

// Compute the pressure at the requested time.  The pressure here is
//   just the ideal-gas equation-of-state.

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "fortran.def"
#include "Grid.h"
#include "CosmologyParameters.h"

/* function prototypes */

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
Eint FindField(Eint f, Eint farray[], Eint n);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);

extern "C" void FORTRAN_NAME(calc_tdust_3d)(Real *d, Real *de, Real *HI, Real *HII, Real *HeI,
                                            Real *HeII, Real *HeIII, Real *HM, Real *H2I,
                                            Real *H2II, Eint *in, Eint *jn, Eint *kn, Eint *nratec,
                                            Eint *iexpand, Eint *ispecies, Eint *idim, Eint *is,
                                            Eint *js, Eint *ks, Eint *ie, Eint *je, Eint *ke,
                                            Real *aye, Real *temstart, Real *temend, Real *gasgra,
                                            Real *utem, Real *uxyz, Real *uaye, Real *urho,
                                            Real *utim, Real *gas_temp, Real *dust_temp);

Eint grid::ComputeDustTemperatureField(Real *temperature, Real *dust_temperature) {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  /* Return if not using MultiSpecies chemistry. */
  if (!MultiSpecies) {
    ENZO_FAIL("Dust temperature calculation requires MultiSpecies > 0.\n");
  }

  Eint DensNum = 0;
  Eint DeNum = 0, HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0, HMNum = 0,
       H2INum = 0, H2IINum = 0, DINum = 0, DIINum = 0, HDINum = 0;

  /* Find Density, if possible. */

  if ((DensNum = FindField(Density, FieldType, NumberOfBaryonFields)) < 0)
    ENZO_FAIL("Cannot find density.");

  FLOAT a = 1.0, dadt;
  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1,
       aUnits = 1;

  /* Find the units. */

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
  if (ComovingCoordinates) {
    CosmologyComputeExpansionFactor(Time + 0.5 * dtFixed, &a, &dadt);

    aUnits = 1.0 / (1.0 + InitialRedshift);
  }
  Real afloat = Real(a);

  /* Find Multi-species fields. */

  if (MultiSpecies) {
    if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                              H2IINum, DINum, DIINum, HDINum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
    }
  }

  /* Call the appropriate FORTRAN routine to do the work. */

  FORTRAN_NAME(calc_tdust_3d)(
      BaryonField[DensNum], BaryonField[DeNum], BaryonField[HINum], BaryonField[HIINum],
      BaryonField[HeINum], BaryonField[HeIINum], BaryonField[HeIIINum], BaryonField[HMNum],
      BaryonField[H2INum], BaryonField[H2IINum], GridDimension, GridDimension + 1,
      GridDimension + 2, &CoolData.NumberOfTemperatureBins, &ComovingCoordinates, &MultiSpecies,
      &GridRank, GridStartIndex, GridStartIndex + 1, GridStartIndex + 2, GridEndIndex,
      GridEndIndex + 1, GridEndIndex + 2, &afloat, &CoolData.TemperatureStart,
      &CoolData.TemperatureEnd, CoolData.gas_grain, &TemperatureUnits, &LengthUnits, &aUnits,
      &DensityUnits, &TimeUnits, temperature, dust_temperature);

  return SUCCESS;
}
