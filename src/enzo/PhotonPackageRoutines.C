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

PhotonPackageEntry::PhotonPackageEntry(void)
{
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
void* PhotonPackageEntry::operator new(size_t object_size)
{
  return PhotonMemoryPool->GetMemory(object_size);
}

void PhotonPackageEntry::operator delete(void* object)
{
  PhotonMemoryPool->FreeMemory(object);
}
#endif

/**********************************************************************/

void PhotonPackageEntry::PrintInfo(void)
{
  FLOAT r[3];
  double u[3];
  pix2vec_nest64((int64_t)(1 << level), ipix, u);
  for (int dim = 0; dim < 3; dim++)
    r[dim] = SourcePosition[dim] + u[dim] * Radius;
  printf("Photons = %g, Type = %" ISYM ", Radius = %" PSYM "\n", Photons, Type, Radius);
  printf("ipix = %ld, level = %ld\n", ipix, level);
  printf("normal = %lf %lf %lf\n", u[0], u[1], u[2]);
  printf("SourcePosition = %" PSYM " %" PSYM " %" PSYM "\n",
         SourcePosition[0], SourcePosition[1], SourcePosition[2]);
  printf("RayPosition = %" PSYM " %" PSYM " %" PSYM "\n", r[0], r[1], r[2]);
}

/**********************************************************************/

void grid::InitializePhotonPackages(void)
{
  if (PhotonPackages == NULL) {
    PhotonPackages = new PhotonPackageEntry;
    PhotonPackages->NextPackage     = NULL;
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

void grid::ResetPhotonPackagePointer(void)
{
  PhotonPackages->NextPackage          = NULL;
  PhotonPackages->PreviousPackage      = NULL;
  PhotonPackages->Photons              = 1.;
  PhotonPackages->Type                 = 0;
  PhotonPackages->Energy               = 0.;
  PhotonPackages->EmissionTimeInterval = 0.;
  PhotonPackages->EmissionTime         = 0.;
  PhotonPackages->CurrentTime          = 0.;
  PhotonPackages->Radius               = 0.;
  PhotonPackages->ipix                 = 0;
  PhotonPackages->level                = 0;
}

int grid::MoveFinishedPhotonsBack(void)
{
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

int grid::CountPhotonNumber(void)
{
  if (MyProcessorNumber != ProcessorNumber)
    return 0;

  int nphotons = 0;
  PhotonPackageEntry *PP = PhotonPackages->NextPackage;
  while (PP != NULL) {
    nphotons++;
    PP = PP->NextPackage;
  }

  return nphotons;
}

int grid::ErrorCheckSource(void)
{
  PhotonPackageEntry *PP;
  for (PP = PhotonPackages->NextPackage; PP; PP = PP->NextPackage) {
    if (PP->CurrentSource != NULL) {
      if ((PP->CurrentSource->LeafID < 0 ||
           PP->CurrentSource->LeafID > 10000) &&
          PP->CurrentSource->LeafID != INT_UNDEFINED) {
        printf("Bad merge...\n");
        return FAIL;
      }
    }
  }
  for (PP = FinishedPhotonPackages->NextPackage; PP; PP = PP->NextPackage) {
    if (PP->CurrentSource != NULL) {
      if ((PP->CurrentSource->LeafID < 0 ||
           PP->CurrentSource->LeafID > 10000) &&
          PP->CurrentSource->LeafID != INT_UNDEFINED) {
        printf("Bad merge...\n");
        return FAIL;
      }
    }
  }
  return SUCCESS;
}

int grid::ErrorCheckPhotonNumber(int level)
{
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;
  int count = 0, fcount = 0;
  PhotonPackageEntry *PP;
  for (PP = PhotonPackages->NextPackage; PP; PP = PP->NextPackage)
    count++;
  for (PP = FinishedPhotonPackages->NextPackage; PP; PP = PP->NextPackage)
    fcount++;
  if (count + fcount != NumberOfPhotonPackages) {
    printf("level %" ISYM ", grid %" ISYM " (%p)\n", level, this->ID, this);
    printf("-> Mismatch between photon count (%" ISYM ", %" ISYM ") and "
           "NumberOfPhotonPackages (%" ISYM ")\n",
           count, fcount, NumberOfPhotonPackages);
    return FAIL;
  }
  return SUCCESS;
}

int grid::ReturnFinishedPhotonCount(void)
{
  int result = 0;
  if (MyProcessorNumber != ProcessorNumber)
    return result;
  PhotonPackageEntry *PP = FinishedPhotonPackages->NextPackage;
  while (PP != NULL) {
    result++;
    PP = PP->NextPackage;
  }
  return result;
}

int grid::ReturnRealPhotonCount(void)
{
  int result = 0;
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
