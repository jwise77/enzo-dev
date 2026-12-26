#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "RadiationSource.h"
#include "TopGridData.h"

void WriteListOfFloats(FILE *fptr, int N, Real floats[]);

// Serializes the GlobalRadiationSources linked list to fptr in the PhotonTest* parameter format
// read by ReadPhotonSources. Computes unit conversions at CurrentTime (code units) so stored
// luminosities are converted back from code units to physical photons s^-1
// (RS->Luminosity / TimeUnits * LengthUnits^3). Positions use enzo::full_prec, Orientation is
// written only when non-NULL (beamed sources), and SED/Energy arrays use WriteListOfFloats.
// Assumes GlobalRadiationSources is a valid sentinel head node; returns SUCCESS or aborts.
int WritePhotonSources(FILE *fptr, FLOAT CurrentTime) {
  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               CurrentTime) == FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  RadiationSourceEntry *RS = GlobalRadiationSources->NextSource;
  int i, nSources = 0;

  while (RS != NULL) {
    nSources++;
    RS = RS->NextSource;
  }

  RS = GlobalRadiationSources->NextSource;

  enzo::print(fptr, "PhotonTestNumberOfSources       = {}\n", nSources);
  for (i = 0; i < nSources; i++) {
    enzo::print(fptr, "PhotonTestSourceType[{}]         = {}\n", i, RS->Type);
    enzo::print(fptr, "PhotonTestSourcePosition[{}]     = {} {} {}\n", i,
                enzo::full_prec(RS->Position[0]), enzo::full_prec(RS->Position[1]),
                enzo::full_prec(RS->Position[2]));
    if (RS->Orientation != NULL) {
      enzo::print(fptr, "PhotonTestSourceOrientation[{}]     = {:g} {:g} {:g}\n", i,
                  RS->Orientation[0], RS->Orientation[1], RS->Orientation[2]);
    }
    enzo::print(fptr, "PhotonTestSourceLuminosity[{}]   = {:g}\n", i,
                RS->Luminosity / TimeUnits * pow(LengthUnits, 3));
    enzo::print(fptr, "PhotonTestSourceLifeTime[{}]     = {:g}\n", i, RS->LifeTime);
    enzo::print(fptr, "PhotonTestSourceCreationTime[{}] = {:g}\n", i, RS->CreationTime);
    enzo::print(fptr, "PhotonTestSourceRampTime[{}]     = {:g}\n", i, RS->RampTime);
    enzo::print(fptr, "PhotonTestSourceEnergyBins[{}]   = {}\n", i, RS->EnergyBins);
    enzo::print(fptr, "PhotonTestSourceSED[{}]          = ", i);
    WriteListOfFloats(fptr, RS->EnergyBins, RS->SED);
    enzo::print(fptr, "PhotonTestSourceEnergy[{}]       = ", i);
    WriteListOfFloats(fptr, RS->EnergyBins, RS->Energy);
    enzo::print(fptr, "\n");
    RS = RS->NextSource;
  }

  return SUCCESS;
}
