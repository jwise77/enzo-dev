#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <memory>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "RadiationSource.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"

#define RT_ENERGY_BINS 4

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);
void ReadListOfFloats(FILE *fptr, Eint N, Real floats[]);
Eint CreateSourceClusteringTree(Eint nShine, SuperSourceData *SourceList,
                                LevelHierarchyEntry *LevelArray[]);

Eint ReadPhotonSources(FILE *fptr, FLOAT CurrentTime) {
  Eint i, source, dim, ret;

  Eint PhotonTestNumberOfSources = 1;
  std::vector<Eint> PhotonTestSourceType(MAX_SOURCES, Isotropic);
  std::vector<Eint> PhotonTestSourceEnergyBins(MAX_SOURCES, 1);
  std::vector<double> PhotonTestSourceLuminosity(MAX_SOURCES, 0.0);
  using PosDim = FLOAT[MAX_DIMENSION];
  std::unique_ptr<PosDim[]> PhotonTestSourcePosition(new PosDim[MAX_SOURCES]);
  std::vector<Real> PhotonTestSourceLifeTime(MAX_SOURCES, 0.0);
  std::vector<Real> PhotonTestSourceCreationTime(MAX_SOURCES,
                                                 (CurrentTime > 0) ? 0.999 * CurrentTime : -1.0);
  std::vector<Real> PhotonTestSourceRampTime(MAX_SOURCES, 0.0);
  std::vector<Real *> PhotonTestSourceSED(MAX_SOURCES, NULL);
  std::vector<Real *> PhotonTestSourceEnergy(MAX_SOURCES, NULL);
  using OrientDim = Real[MAX_DIMENSION];
  std::unique_ptr<OrientDim[]> PhotonTestSourceOrientation(new OrientDim[MAX_SOURCES]);

  // Set defaults

  for (source = 0; source < MAX_SOURCES; source++) {
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      PhotonTestSourcePosition[source][dim] = 0.5 * (DomainLeftEdge[dim] + DomainRightEdge[dim]);
    }
    PhotonTestSourceOrientation[source][0] = PhotonTestSourceOrientation[source][1] = 0.0;
    PhotonTestSourceOrientation[source][2] = 1.0;
  }

  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               CurrentTime) == FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  char line[MAX_LINE_LENGTH];
  char *delims = (char *)" ";
  char *value;
  Eint count;
  bool EnergyBinsDefined = false;

  /* read input from file */
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;
    ret += enzo::read_param(line, "PhotonTestNumberOfSources", PhotonTestNumberOfSources);
    if (enzo::read_param_indexed(line, "PhotonTestSourceType", PhotonTestSourceType.data(),
                                 MAX_SOURCES) == 1) {
      ret++;
      if (debug)
        enzo::print(stdout, "ReadPhotonSources: Reading Parameters of Source...\n");
    }
    ret += enzo::read_param_indexed_array(line, "PhotonTestSourcePosition",
                                          PhotonTestSourcePosition.get(), MAX_SOURCES);
    ret += enzo::read_param_indexed(line, "PhotonTestSourceLuminosity",
                                    PhotonTestSourceLuminosity.data(), MAX_SOURCES);
    ret += enzo::read_param_indexed(line, "PhotonTestSourceCreationTime",
                                    PhotonTestSourceCreationTime.data(), MAX_SOURCES);
    ret += enzo::read_param_indexed(line, "PhotonTestSourceLifeTime",
                                    PhotonTestSourceLifeTime.data(), MAX_SOURCES);
    ret += enzo::read_param_indexed(line, "PhotonTestSourceRampTime",
                                    PhotonTestSourceRampTime.data(), MAX_SOURCES);
    ret += enzo::read_param_indexed_array(line, "PhotonTestSourceOrientation",
                                          PhotonTestSourceOrientation.get(), MAX_SOURCES);
    if (enzo::read_param_indexed(line, "PhotonTestSourceEnergyBins",
                                 PhotonTestSourceEnergyBins.data(), MAX_SOURCES) == 1) {
      ret++;
      EnergyBinsDefined = true;
    }
    const char *sed_vals = nullptr;
    if (enzo::match_indexed_param(line, "PhotonTestSourceSED", source, sed_vals) && source >= 0 &&
        source < MAX_SOURCES) {
      if (!EnergyBinsDefined)
        ENZO_FAIL("Must define PhotonTestSourceEnergyBins before SED!");
      PhotonTestSourceSED[source] = new Real[PhotonTestSourceEnergyBins[source] + 1];
      char sed_buf[MAX_LINE_LENGTH];
      enzo::format_to_buf(sed_buf, "{}", sed_vals);
      value = strtok(sed_buf, delims);
      count = 0;
      while (value != NULL) {
        PhotonTestSourceSED[source][count++] = atof(value);
        value = strtok(NULL, delims);
        ret++;
      }
    }
    const char *energy_vals = nullptr;
    if (enzo::match_indexed_param(line, "PhotonTestSourceEnergy", source, energy_vals) &&
        source >= 0 && source < MAX_SOURCES) {
      if (!EnergyBinsDefined)
        ENZO_FAIL("Must define PhotonTestSourceEnergyBins before Energies!");
      PhotonTestSourceEnergy[source] = new Real[PhotonTestSourceEnergyBins[source] + 1];
      char energy_buf[MAX_LINE_LENGTH];
      enzo::format_to_buf(energy_buf, "{}", energy_vals);
      value = strtok(energy_buf, delims);
      count = 0;
      while (value != NULL) {
        PhotonTestSourceEnergy[source][count++] = atof(value);
        value = strtok(NULL, delims);
        ret++;
      }
    }

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "PhotonTestSource") && line[0] != '#')
      if (MyProcessorNumber == ROOT_PROCESSOR)
        enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n",
                    line);

  }  // ENDWHILE line

  // Set default SED and energies if not user-defined

  for (source = 0; source < PhotonTestNumberOfSources; source++) {
    if (PhotonTestSourceSED[source] == NULL) {
      PhotonTestSourceSED[source] = new Real[PhotonTestSourceEnergyBins[source]];
      PhotonTestSourceSED[source][0] = 1;
      for (i = 1; i < PhotonTestSourceEnergyBins[source]; i++)
        PhotonTestSourceSED[source][i] = 0;
    }
    if (PhotonTestSourceEnergy[source] == NULL) {
      PhotonTestSourceEnergy[source] = new Real[PhotonTestSourceEnergyBins[source]];
      PhotonTestSourceEnergy[source][0] = 14.6;
      for (i = 1; i < PhotonTestSourceEnergyBins[source]; i++)
        PhotonTestSourceEnergy[source][i] = 0;
    }
  }

  // normalize SED

  Real totSED, sum;
  for (source = 0; source < PhotonTestNumberOfSources; source++) {
    totSED = 0.;
    for (i = 0; i < PhotonTestSourceEnergyBins[source]; i++)
      totSED += PhotonTestSourceSED[source][i];
    for (i = 0; i < PhotonTestSourceEnergyBins[source]; i++)
      PhotonTestSourceSED[source][i] /= totSED;
  }

  // list head:
  GlobalRadiationSources = new RadiationSourceEntry;
  GlobalRadiationSources->NextSource = NULL;
  GlobalRadiationSources->PreviousSource = NULL;
  for (i = 0; i < PhotonTestNumberOfSources; i++) {
    if (debug)
      enzo::print(stdout, "ReadPhotonSources: {} {:g} {:g} {:g}\n", i,
                  PhotonTestSourceLuminosity[i], TimeUnits, LengthUnits);
    PhotonTestSourceLuminosity[i] *= TimeUnits / pow(LengthUnits, 3);
    if (debug)
      enzo::print(stdout, "ReadPhotonSources: {}  {:g}\n", i, PhotonTestSourceLuminosity[i]);
    RadiationSourceEntry *RadSources;
    RadSources = new RadiationSourceEntry;
    RadSources->PreviousSource = GlobalRadiationSources;
    RadSources->NextSource = GlobalRadiationSources->NextSource;
    RadSources->SuperSource = NULL;
    RadSources->GridID = INT_UNDEFINED;
    RadSources->GridLevel = INT_UNDEFINED;
    RadSources->Type = PhotonTestSourceType[i];
    RadSources->Luminosity = PhotonTestSourceLuminosity[i];
    RadSources->LifeTime = PhotonTestSourceLifeTime[i];
    RadSources->RampTime = PhotonTestSourceRampTime[i];
    RadSources->CreationTime = PhotonTestSourceCreationTime[i];
    RadSources->Position = new FLOAT[3];
    RadSources->Position[0] = PhotonTestSourcePosition[i][0];
    RadSources->Position[1] = PhotonTestSourcePosition[i][1];
    RadSources->Position[2] = PhotonTestSourcePosition[i][2];
    RadSources->EnergyBins = PhotonTestSourceEnergyBins[i];
    RadSources->Energy = new Real[PhotonTestSourceEnergyBins[i]];
    RadSources->SED = new Real[PhotonTestSourceEnergyBins[i]];
    RadSources->AddedEmissivity = false;
    for (Eint j = 0; j < PhotonTestSourceEnergyBins[i]; j++) {
      RadSources->Energy[j] = PhotonTestSourceEnergy[i][j];
      RadSources->SED[j] = PhotonTestSourceSED[i][j];
    }
    if (RadSources->Type == Beamed) {
      RadSources->Orientation = new Real[3];
      sum = 0;  // for normalization
      for (dim = 0; dim < MAX_DIMENSION; dim++) {
        RadSources->Orientation[dim] = PhotonTestSourceOrientation[i][dim];
        sum += PhotonTestSourceOrientation[i][dim] * PhotonTestSourceOrientation[i][dim];
      }
      sum = sqrt(sum);
      for (dim = 0; dim < MAX_DIMENSION; dim++)
        RadSources->Orientation[dim] /= sum;
    } else {
      RadSources->Orientation = NULL;
    }

    if (RadSources->Type != Isotropic && RadSources->Type != Beamed &&
        RadSources->Type != Episodic) {
      if (MyProcessorNumber == ROOT_PROCESSOR)
        enzo::print(stderr,
                    "PhotonTestSourceType must be 1, -2, -3.\n\tChanging to 1 (isotropic)\n");
      RadSources->Type = Isotropic;
    }

    GlobalRadiationSources->NextSource = RadSources;
  }

  /* Delete allocated memory for temporary (for I/O) photon sources */

  for (source = 0; source < MAX_SOURCES; source++) {
    delete[] PhotonTestSourceEnergy[source];
    delete[] PhotonTestSourceSED[source];
  }

  /* Create tree that clusters the sources if requested */

  /* While creating tree (type SuperSource), compute position of the
     super source in each leaf. */

  if (RadiativeTransferSourceClustering == TRUE)
    if (CreateSourceClusteringTree(0, NULL, NULL) == FAIL) {
      ENZO_FAIL("Error in CreateSourceClusteringTree.\n");
    }

  return SUCCESS;
}
