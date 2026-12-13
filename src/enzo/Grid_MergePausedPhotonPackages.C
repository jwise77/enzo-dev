#define DEBUG 0
/***********************************************************************
/
/  GRID CLASS (MERGE PAUSED PHOTON PACKAGES AND PUT BACK INTO MAIN LIST)
/
/  written by: John Wise
/  date:       September, 2008
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <algorithm>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "ExternalBoundary.h"
#include "Fluxes.h"
#include "GridList.h"
#include "Grid.h"
#include "SortCompareFunctions.h"

PhotonPackageEntry *DeletePhotonPackage(PhotonPackageEntry *PP);
void InsertPhotonAfter(PhotonPackageEntry *&Node, PhotonPackageEntry *&NewNode);
PhotonPackageEntry *LinkedListToArray(PhotonPackageEntry *Node, Eint n);

std::int32_t compare_pix(const void *a, const void *b) {
  PhotonPackageEntry *ia = (PhotonPackageEntry *)a;
  PhotonPackageEntry *ib = (PhotonPackageEntry *)b;
  if (ia->ipix < ib->ipix)
    return -1;
  else if (ia->ipix > ib->ipix)
    return 1;
  return 0;
}
std::int32_t compare_lvl(const void *a, const void *b) {
  PhotonPackageEntry *ia = (PhotonPackageEntry *)a;
  PhotonPackageEntry *ib = (PhotonPackageEntry *)b;
  if (ia->level < ib->level)
    return -1;
  else if (ia->level > ib->level)
    return 1;
  return 0;
}
std::int32_t compare_ss(const void *a, const void *b) {
  PhotonPackageEntry *ia = (PhotonPackageEntry *)a;
  PhotonPackageEntry *ib = (PhotonPackageEntry *)b;
  // Sort by source, then level, then pixel number, then photon type
  if (ia->CurrentSource < ib->CurrentSource)
    return -1;
  else if (ia->CurrentSource > ib->CurrentSource)
    return 1;
  else {
    if (ia->level < ib->level)
      return -1;
    else if (ia->level > ib->level)
      return 1;
    else {
      if (ia->ipix < ib->ipix)
        return -1;
      else if (ia->ipix > ib->ipix)
        return 1;
      else {
        if (ia->Type < ib->Type)
          return -1;
        else if (ia->Type > ib->Type)
          return 1;
        else
          return 0;
      }
    }
  }
}

Eint grid::MergePausedPhotonPackages() {
  if (PausedPhotonPackages->NextPackage == NULL)
    return 0;

  Eint i, dim, nphotons;
  PhotonPackageEntry *PP, *TempPP;

  /* It's easier to sort an array with qsort rather than a linked
     list, so let's put the photons in a temp. array.  After sorting
     we should reassign the links. */

  nphotons = 0;
  PP = PausedPhotonPackages->NextPackage;
  while (PP != NULL) {
    PP = PP->NextPackage;
    nphotons++;
  }

  PP = PausedPhotonPackages->NextPackage;
  TempPP = LinkedListToArray(PP, nphotons);

  /* Sort by super source, then on level for each source, then on
     pixel number, last on photon type. */

  if (DEBUG) {
    enzo::print("========== BEFORE SORTING ==========\n");
    for (i = 0; i < nphotons; i++)
      enzo::print("photon {}: type {}, lvl {}, pix {}, r={}, L={:g}, CSRC={:p}\n", i,
                  TempPP[i].Type, (long)TempPP[i].level, (long)TempPP[i].ipix,
                  enzo::full_prec(TempPP[i].Radius), TempPP[i].Photons,
                  static_cast<const void *>((void *)TempPP[i].CurrentSource));
  }

  qsort(TempPP, nphotons, sizeof(PhotonPackageEntry), compare_ss);
  //std::sort(TempPP, TempPP+nphotons, cmp_ss());

  if (DEBUG) {
    enzo::print("========== AFTER ALL SORTING ==========\n");
    for (i = 0; i < nphotons; i++)
      enzo::print("photon {}: type {}, lvl {}, pix {}, r={}, L={:g}, CSRC={:p}\n", i,
                  TempPP[i].Type, (long)TempPP[i].level, (long)TempPP[i].ipix,
                  enzo::full_prec(TempPP[i].Radius), TempPP[i].Photons,
                  static_cast<const void *>((void *)TempPP[i].CurrentSource));
  }

  /* Now that the list is sorted, we can easily merge pixels with the
     same pixel number, level, and type */

  if (DEBUG)
    enzo::print("========== AFTER MERGING ==========\n");

  PhotonPackageEntry *NewPack = NULL;
  Eint match, merges = 0;
  Real weight;
  for (i = 0; i < nphotons; i++) {
    //    if (TempPP[i].Photons <= tiny_number)
    //      continue;

    if (i > 0)
      match = ((TempPP[i].level == TempPP[i - 1].level) && (TempPP[i].ipix == TempPP[i - 1].ipix) &&
               (TempPP[i].Type == TempPP[i - 1].Type) &&
               (TempPP[i].CurrentSource == TempPP[i - 1].CurrentSource));
    else
      match = FALSE;

    if (match) {
      // Add photons to the current package
      weight = TempPP[i].Photons;
      NewPack->Photons += weight;
      NewPack->EmissionTimeInterval += TempPP[i].EmissionTimeInterval * weight;
      //NewPack->Radius += TempPP[i].Radius * weight;
      NewPack->ColumnDensity += TempPP[i].ColumnDensity * weight;
      this->NumberOfPhotonPackages--;
    } else {  // ENDIF match

      // First put the previous package (after correcting several
      // values for weighted averages) in the linked list if not NULL
      if (NewPack != NULL) {
        //NewPack->Radius /= NewPack->Photons;
        NewPack->EmissionTimeInterval /= NewPack->Photons;
        NewPack->ColumnDensity /= NewPack->Photons;
        if (DEBUG)
          enzo::print("photon {}: type {}, lvl {}, pix {}, r={}, L={:g}, CSRC={:p}\n", merges,
                      NewPack->Type, (long)NewPack->level, (long)NewPack->ipix,
                      enzo::full_prec(NewPack->Radius), NewPack->Photons,
                      static_cast<const void *>((void *)NewPack->CurrentSource));
        InsertPhotonAfter(this->PhotonPackages, NewPack);
      }

      // Create a new package
      NewPack = new PhotonPackageEntry;
      weight = TempPP[i].Photons;
      NewPack->Photons = TempPP[i].Photons;
      NewPack->Type = TempPP[i].Type;
      NewPack->Energy = TempPP[i].Energy;
      NewPack->CrossSection = TempPP[i].CrossSection;
      NewPack->EmissionTimeInterval = TempPP[i].EmissionTimeInterval * weight;
      NewPack->EmissionTime = TempPP[i].EmissionTime;
      NewPack->CurrentTime = TempPP[i].CurrentTime;
      NewPack->Radius = TempPP[i].Radius;
      NewPack->ColumnDensity = TempPP[i].ColumnDensity * weight;
      NewPack->ipix = TempPP[i].ipix;
      NewPack->level = TempPP[i].level;
      NewPack->SourcePositionDiff = 0.0;
      for (dim = 0; dim < MAX_DIMENSION; dim++)
        NewPack->SourcePosition[dim] = TempPP[i].SourcePosition[dim];

      // go up one level up in the source tree
      NewPack->CurrentSource = TempPP[i].CurrentSource->ParentSource;

      merges++;
    }  // ENDELSE match
  }  // ENDFOR photons

  // Insert the last ray into the linked list
  if (NewPack != NULL) {
    //NewPack->Radius /= NewPack->Photons;
    NewPack->EmissionTimeInterval /= NewPack->Photons;
    NewPack->ColumnDensity /= NewPack->Photons;
    if (DEBUG)
      enzo::print("photon {}: type {}, lvl {}, pix {}, r={}, L={:g}, CSRC={:p}\n", merges,
                  NewPack->Type, (long)NewPack->level, (long)NewPack->ipix,
                  enzo::full_prec(NewPack->Radius), NewPack->Photons,
                  static_cast<const void *>((void *)NewPack->CurrentSource));
    InsertPhotonAfter(this->PhotonPackages, NewPack);
  }

  /* Delete all paused packages and cleanup temporary arrays */

  PP = PausedPhotonPackages->NextPackage;
  while (PP != NULL) {
    PP = DeletePhotonPackage(PP);
    PP = PP->NextPackage;
  }
  PausedPhotonPackages->NextPackage = NULL;
  PausedPhotonPackages->PreviousPackage = NULL;
  delete[] TempPP;

  if (DEBUG)
    enzo::print("P{}: MergePausedPhotonPackages (Grid {}): {} => {} photons\n", MyProcessorNumber,
                this->ID, nphotons, merges);

  return merges;
}
