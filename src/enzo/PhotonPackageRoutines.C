/***********************************************************************
/
/  PHOTON PACKAGE ROUTINES
/
/  written by: John Wise
/  date:       February, 2010
/  modified1:  
/
/  PURPOSE: Constructs a Linked List of Photon Packages including data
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
#ifdef MEMORY_POOL
#include "MemoryPool.h"
#endif
#include "PhotonPackage.h"
#include "RadiativeTransferHealpixRoutines64.h"

PhotonPackageEntry::PhotonPackageEntry(void) {
  NextPackage = NULL;
  PreviousPackage = NULL;
  CurrentSource = NULL;
  Photons = 0.0;
  Type = 0;
  Energy = 0.0;
  CrossSection = 0.0;
  EmissionTimeInterval = 0.0;
  EmissionTime = 0.0;
  CurrentTime = 0.0;
  Radius = 0.0;
  ColumnDensity = 0.0;
  ipix = 0;
  level = 0;
  SourcePosition[0] = 0.0;
  SourcePosition[1] = 0.0;
  SourcePosition[2] = 0.0;
  SourcePositionDiff = 0.0;
}

/**********************************************************************/

#ifdef MEMORY_POOL
void *PhotonPackageEntry::operator new(size_t object_size) {
  void *ptr = NULL;
#ifdef _OPENMP
#pragma omp critical(photon_mempool)
#endif
  {
    ptr = PhotonMemoryPool->GetMemory(object_size);
  }
  return ptr;
}

void PhotonPackageEntry::operator delete(void *object) {
#ifdef _OPENMP
#pragma omp critical(photon_mempool)
#endif
  {
    PhotonMemoryPool->FreeMemory(object);
  }
}
#endif

/**********************************************************************/

void PhotonPackageEntry::PrintInfo(void) {
  FLOAT r[3];
  double u[3];
  pix2vec_nest64((int64_t)(1 << level), ipix, u);
  for (Eint dim = 0; dim < 3; dim++)
    r[dim] = SourcePosition[dim] + u[dim] * Radius;
  enzo::print("Photons = {:g}, Type = {}, Radius = {:f}\n", Photons, Type, Radius);
  enzo::print("ipix = {}, level = {}\n", ipix, level);
  enzo::print("normal = {:f} {:f} {:f}\n", u[0], u[1], u[2]);
  enzo::print("SourcePosition = {:f} {:f} {:f}\n", SourcePosition[0], SourcePosition[1],
              SourcePosition[2]);
  enzo::print("RayPosition = {:f} {:f} {:f}\n", r[0], r[1], r[2]);
}

/**********************************************************************/

void grid::InitializePhotonPackages(void) {
  if (PhotonPackages == NULL) {
    PhotonPackages = new PhotonPackageEntry;
    PhotonPackages->NextPackage = NULL;
    PhotonPackages->PreviousPackage = NULL;
  }
  if (FinishedPhotonPackages == NULL) {
    FinishedPhotonPackages = new PhotonPackageEntry;
    FinishedPhotonPackages->NextPackage = NULL;
    FinishedPhotonPackages->PreviousPackage = NULL;
  }
  if (PausedPhotonPackages == NULL) {
    PausedPhotonPackages = new PhotonPackageEntry;
    PausedPhotonPackages->NextPackage = NULL;
    PausedPhotonPackages->PreviousPackage = NULL;
  }
}

void grid::ResetPhotonPackagePointer(void) {
  PhotonPackages->NextPackage = NULL;
  PhotonPackages->PreviousPackage = NULL;
  PhotonPackages->Photons = 1.;
  PhotonPackages->Type = 0;
  PhotonPackages->Energy = 0.;
  PhotonPackages->EmissionTimeInterval = 0.;
  PhotonPackages->EmissionTime = 0.;
  PhotonPackages->CurrentTime = 0.;
  PhotonPackages->Radius = 0.;
  PhotonPackages->ipix = 0;
  PhotonPackages->level = 0;
}

Eint grid::MoveFinishedPhotonsBack(void) {
  PhotonPackageEntry *FPP = FinishedPhotonPackages->NextPackage;

  if (FPP != NULL) {
    PhotonPackageEntry *PP = PhotonPackages;
    while (PP->NextPackage != NULL)
      PP = PP->NextPackage;

    FPP->PreviousPackage = PP;
    PP->NextPackage = FPP;
  }

  FinishedPhotonPackages->PreviousPackage = NULL;
  FinishedPhotonPackages->NextPackage = NULL;

  return SUCCESS;
}

Eint grid::CountPhotonNumber(void) {
  if (MyProcessorNumber != ProcessorNumber)
    return 0;

  Eint nphotons = 0;
  PhotonPackageEntry *PP = PhotonPackages->NextPackage;
  while (PP != NULL) {
    nphotons++;
    PP = PP->NextPackage;
  }

  return nphotons;
}

Eint grid::ErrorCheckSource(void) {
  PhotonPackageEntry *PP;
  for (PP = PhotonPackages->NextPackage; PP; PP = PP->NextPackage) {
    if (PP->CurrentSource != NULL) {
      if ((PP->CurrentSource->LeafID < 0 || PP->CurrentSource->LeafID > 10000) &&
          PP->CurrentSource->LeafID != INT_UNDEFINED) {
        enzo::print("Bad merge...\n");
        return FAIL;
      }
    }
  }
  for (PP = FinishedPhotonPackages->NextPackage; PP; PP = PP->NextPackage) {
    if (PP->CurrentSource != NULL) {
      if ((PP->CurrentSource->LeafID < 0 || PP->CurrentSource->LeafID > 10000) &&
          PP->CurrentSource->LeafID != INT_UNDEFINED) {
        enzo::print("Bad merge...\n");
        return FAIL;
      }
    }
  }
  return SUCCESS;
}

Eint grid::ErrorCheckPhotonNumber(Eint level) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;
  Eint count = 0, fcount = 0;
  PhotonPackageEntry *PP;
  for (PP = PhotonPackages->NextPackage; PP; PP = PP->NextPackage)
    count++;
  for (PP = FinishedPhotonPackages->NextPackage; PP; PP = PP->NextPackage)
    fcount++;
  if (count + fcount != NumberOfPhotonPackages) {
    enzo::print("level {}, grid {} ({:p})\n", level, this->ID, static_cast<const void *>(this));
    enzo::print("-> Mismatch between photon count ({}, {}) and NumberOfPhotonPackages ({})\n",
                count, fcount, NumberOfPhotonPackages);
    return FAIL;
  }
  return SUCCESS;
}

Eint grid::ReturnFinishedPhotonCount(void) {
  Eint result = 0;
  if (MyProcessorNumber != ProcessorNumber)
    return result;
  PhotonPackageEntry *PP = FinishedPhotonPackages->NextPackage;
  while (PP != NULL) {
    result++;
    PP = PP->NextPackage;
  }
  return result;
}

Eint grid::ReturnRealPhotonCount(void) {
  Eint result = 0;
  if (MyProcessorNumber != ProcessorNumber)
    return result;
  PhotonPackageEntry *PP = PhotonPackages->NextPackage;
  while (PP != NULL) {
    result++;
    PP = PP->NextPackage;
  }
  PP = FinishedPhotonPackages->NextPackage;
  while (PP != NULL) {
    result++;
    PP = PP->NextPackage;
  }
  return result;
}
