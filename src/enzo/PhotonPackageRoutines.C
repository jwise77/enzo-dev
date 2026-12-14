/***********************************************************************
/
/  PHOTON PACKAGE ROUTINES (SOA IMPLEMENTATION)
/
/  written by: John Wise
/  date:       February, 2010
/  modified1:  December, 2026 (Pointer-free PhotonPackageSoA refactor)
/
/  PURPOSE: Lifecycle and diagnostic helpers for grid photon SoAs.
/
************************************************************************/
#include <stdlib.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "PhotonPackage.h"
#include "RadiativeTransferHealpixRoutines64.h"

void PrintPhotonRayInfo(const PhotonRaySlot &ray) {
  FLOAT r[3];
  double u[3];
  pix2vec_nest64(static_cast<int64_t>(1LL << ray.level), static_cast<int64_t>(ray.ipix), u);
  r[0] = ray.SourcePositionX + u[0] * ray.Radius;
  r[1] = ray.SourcePositionY + u[1] * ray.Radius;
  r[2] = ray.SourcePositionZ + u[2] * ray.Radius;
  enzo::print("Photons = {:g}, Type = {}, Radius = {:f}\n", ray.Photons, ray.Type, ray.Radius);
  enzo::print("ipix = {}, level = {}\n", ray.ipix, ray.level);
  enzo::print("normal = {:f} {:f} {:f}\n", u[0], u[1], u[2]);
  enzo::print("SourcePosition = {:f} {:f} {:f}\n", ray.SourcePositionX, ray.SourcePositionY,
              ray.SourcePositionZ);
  enzo::print("RayPosition = {:f} {:f} {:f}\n", r[0], r[1], r[2]);
}

/**********************************************************************/

void grid::InitializePhotonPackages(void) {
  PhotonPackages.clear();
  FinishedPhotonPackages.clear();
  PausedPhotonPackages.clear();
  NumberOfPhotonPackages = 0;
}

void grid::ResetPhotonPackagePointer(void) {
  PhotonPackages.clear();
  NumberOfPhotonPackages = static_cast<Eint>(FinishedPhotonPackages.size());
}

Eint grid::MoveFinishedPhotonsBack(void) {
  if (!FinishedPhotonPackages.empty()) {
    PhotonPackages.append_all(FinishedPhotonPackages);
    FinishedPhotonPackages.clear();
  }
  NumberOfPhotonPackages = static_cast<Eint>(PhotonPackages.size());
  return SUCCESS;
}

Eint grid::CountPhotonNumber(void) {
  if (MyProcessorNumber != ProcessorNumber)
    return 0;
  return static_cast<Eint>(PhotonPackages.size());
}

Eint grid::ErrorCheckSource(void) {
  const std::size_t n_act = PhotonPackages.size();
  for (std::size_t i = 0; i < n_act; i++) {
    const std::int32_t sid = PhotonPackages.SuperSourceID[i];
    if (sid != -1 && (sid < 0 || sid > 1000000) && sid != INT_UNDEFINED) {
      enzo::print("Bad merge (active SuperSourceID = {})...\n", sid);
      return FAIL;
    }
  }
  const std::size_t n_fin = FinishedPhotonPackages.size();
  for (std::size_t i = 0; i < n_fin; i++) {
    const std::int32_t sid = FinishedPhotonPackages.SuperSourceID[i];
    if (sid != -1 && (sid < 0 || sid > 1000000) && sid != INT_UNDEFINED) {
      enzo::print("Bad merge (finished SuperSourceID = {})...\n", sid);
      return FAIL;
    }
  }
  return SUCCESS;
}

Eint grid::ErrorCheckPhotonNumber(Eint level) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;
  const Eint count = static_cast<Eint>(PhotonPackages.size());
  const Eint fcount = static_cast<Eint>(FinishedPhotonPackages.size());
  if (count + fcount != NumberOfPhotonPackages) {
    enzo::print("level {}, grid {} ({:p})\n", level, this->ID, static_cast<const void *>(this));
    enzo::print("-> Mismatch between photon count ({}, {}) and NumberOfPhotonPackages ({})\n",
                count, fcount, NumberOfPhotonPackages);
    return FAIL;
  }
  return SUCCESS;
}

Eint grid::ReturnFinishedPhotonCount(void) {
  if (MyProcessorNumber != ProcessorNumber)
    return 0;
  return static_cast<Eint>(FinishedPhotonPackages.size());
}

Eint grid::ReturnRealPhotonCount(void) {
  if (MyProcessorNumber != ProcessorNumber)
    return 0;
  return static_cast<Eint>(PhotonPackages.size() + FinishedPhotonPackages.size());
}
