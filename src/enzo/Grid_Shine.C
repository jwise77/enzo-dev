#define DEBUG 0
#define MYPROC MyProcessorNumber == ProcessorNumber
/***********************************************************************
/
/  GRID CLASS (CREATES PHOTON PACKAGES AT RADIATION SOURCE POSITION)
/
/  written by: Tom Abel
/  date:       August, 2003
/  modified1:  December, 2026 (Direct PhotonPackageSoA emission + HealpixRayTable)
/
/  PURPOSE:  Creates PhotonPackages in SoA layout for a radiation source.
/
/  INPUTS:
/    RadiationSource - type RadiationSourceEntry defining source
************************************************************************/
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <time.h>
#include <cmath>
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
#include "PhotonPackage.h"
#include "RadiativeTransferRayTables.h"
#include "rt/SuperSourceBuilder.h"

RadiationSourceEntry *DeleteRadiationSource(RadiationSourceEntry *RS);
FLOAT FindCrossSection(int type, Real energy);

// Emits adaptive-ray PhotonPackages in SoA layout from RadiationSource using its SED and
// episodic/continuous luminosity ramp at PhotonTime over dtPhoton, defaulting beam orientation
// to +z when unset and cell size fallback to TopGridDx[0]. Must run on the grid-owning MPI
// rank (MyProcessorNumber == ProcessorNumber); no-op if RadiationSource == NULL.
int grid::Shine(RadiationSourceEntry *RadiationSource) {
  if (MyProcessorNumber != ProcessorNumber || RadiationSource == NULL)
    return SUCCESS;

  RadiationSourceEntry *RS = RadiationSource;
  Real orient[3] = {Real(0), Real(0), Real(1)};
  if (RS->Orientation != NULL) {
    for (int d = 0; d < 3; ++d) {
      orient[d] = RS->Orientation[d];
    }
  }
  const double ramp = enzo::rt::ComputeSourceRampPercent(RS->Type, Episodic, PhotonTime, dtPhoton,
                                                         RS->CreationTime, RS->RampTime);
  const double eff_lum = ramp * static_cast<double>(RS->Luminosity);
  const std::int32_t ss_id =
      (RS->SuperSource != NULL) ? static_cast<std::int32_t>(RS->SuperSource->LeafID) : -1;
  const Real fallback_dx = (TopGridDx[0] > Real(0)) ? TopGridDx[0] : Real(1);
  return enzo::rt::EmitPhotonRaysFromSpectrum(this, RS->Position, RS->Type, orient, eff_lum,
                                              RS->EnergyBins, RS->Energy, RS->SED, fallback_dx,
                                              ss_id, nullptr, 1, 0, nullptr);
}
