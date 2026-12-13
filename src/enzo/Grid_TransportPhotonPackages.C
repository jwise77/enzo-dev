#define DEBUG 0
#define MYPROC MyProcessorNumber == ProcessorNumber
/***********************************************************************
/
/  GRID CLASS (TRANSPORT PHOTON PACKAGES)
/
/  written by: Tom Abel
/  date:       August, 2003
/  modified1:
/
/  PURPOSE: This is the heart of the radiative transfer algorithm.
/    On each Grid we initialize photo and heating rates and then call
/    WalkPhotonPackage so all photon packages are transported along their
/    own directions and the photo-ionization and heating rates on 
/    on the grid are updated on the fly. 
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/
#ifdef _OPENMP
#include <omp.h>
#endif /* _OPENMP */
#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <vector>
#include "ErrorExceptions.h"
#include "EnzoTiming.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "ExternalBoundary.h"
#include "Fluxes.h"
#include "GridList.h"
#include "Grid.h"
#include "PhotonPackage.h"
#include "ListOfPhotonsToMove.h"
#include "phys_constants.h"

void InsertPhotonAfter(PhotonPackageEntry *&Node, PhotonPackageEntry *&NewNode);
void MergePhotonLists(PhotonPackageEntry *&Node1, PhotonPackageEntry *&Node2);
void MergePhotonMoveLists(ListOfPhotonsToMove *&Node1, ListOfPhotonsToMove *&Node2);
PhotonPackageEntry *PopPhoton(PhotonPackageEntry *&Node);
PhotonPackageEntry *DeletePhotonPackage(PhotonPackageEntry *PP);
Eint FindField(Eint field, Eint farray[], Eint numfields);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);

Eint grid::TransportPhotonPackages(Eint level, Eint finest_level,
                                   ListOfPhotonsToMove **PhotonsToMove, Eint GridNum, grid **Grids0,
                                   Eint nGrids0, grid *ParentGrid, grid *CurrentGrid) {
  Eint i, dim, count;

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  if (NumberOfBaryonFields == 0 || MultiSpecies < 1)
    return SUCCESS;

  if (RadiativeTransfer < 1)
    return SUCCESS;

  if (RadiativeTransfer > 0 && GridRank < 3) {
    ENZO_FAIL("Transfer in less than 3D is not implemented!\n");
  }

  TIMER_START("TransportPhotons");

  if (PhotonPackages->NextPackage == NULL) {
    TIMER_STOP("TransportPhotons");
    return SUCCESS;
  }

  START_GRID_TIMER;

  /* Get units. */
  double MassUnits, RT_Units;
  Real LengthUnits, TimeUnits, TemperatureUnits, VelocityUnits, DensityUnits;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               PhotonTime) == FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }
  MassUnits = (double)DensityUnits * enzo::pow(LengthUnits, 3.0);
  RT_Units = (double)TimeUnits * enzo::pow(LengthUnits, -3.0);

  /* speed of light in code units. note this one is independent of
     a(t), and Modify the photon propagation speed by this
     parameter */

  Real LightSpeed;
  LightSpeed = RadiativeTransferPropagationSpeedFraction * (clight / VelocityUnits);

  Real DomainWidth[MAX_DIMENSION];
  //double FinestCellVolume = pow(RefineBy, -3*(finest_level-level));
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
    //FinestCellVolume *= CellWidth[dim][0];
  }

  // if (DEBUG) fprintf(stdout,"TransportPhotonPackage: initialize fields.\n");
  // if (DEBUG) fprintf(stdout,"TransportPhotonPackage: %" ISYM" %" ISYM" .\n",
  // 		     GridStartIndex[0], GridEndIndex[0]);

  PhotonPackageEntry *PP, *SavedPP;
  PP = PhotonPackages;

  if (DEBUG) {
    count = 0;
    while ((PP->NextPackage) != NULL) {
      count++;
      PP = PP->NextPackage;
    }
    enzo::print(stdout, "TransportPhotonPackage: done initializing.\n");
    enzo::print(stdout, "[{}] counted {} packages\n", this->ID, count);
  }

  /* If requested, make vertex centered field (only when it doesn't
     exist ... see inside routine). */

  if (RadiativeTransferInterpolateField)
    for (i = 0; i < NumberOfBaryonFields; i++)
      if (FieldsToInterpolate[i] == TRUE)
        if (this->ComputeVertexCenteredField(i) == FAIL) {
          ENZO_VFAIL("Error in grid->ComputeVertexCenteredField (field {}).\n", i)
        }

  /* Calculate minimum photon flux before a ray is deleted */

  const double alphaB = 2.6e-13;
  Real MinimumPhotonFlux, RecombinationTime;
  Eint gmethod = INT_UNDEFINED;
  for (i = 0; i < MAX_FLAGGING_METHODS; i++)
    if (CellFlaggingMethod[i] == 2)
      gmethod = i;
  if (gmethod == INT_UNDEFINED)
    MinimumPhotonFlux = enzo::pow(TopGridDx[0], GridRank) * enzo::pow(RefineBy, level);  // estimate
  else
    MinimumPhotonFlux = MinimumMassForRefinement[gmethod] *
                        enzo::pow(RefineBy, level * MinimumMassForRefinementLevelExponent[gmethod]);
  if (ComovingCoordinates)
    MinimumPhotonFlux *= (Real)((RT_Units / TimeUnits) * (MassUnits / mh) * dtPhoton /
                                (PhotonTime * RadiativeTransferHubbleTimeFraction));
  else {
    RecombinationTime = 1.0 / (alphaB * DensityUnits / mh) / TimeUnits;
    MinimumPhotonFlux *=
        (Real)((RT_Units / TimeUnits) * (MassUnits / mh) * dtPhoton / (10 * RecombinationTime));
  }

  count = 0;
  PP = PhotonPackages;
  while (PP->NextPackage != NULL) {
    count++;
    PP = PP->NextPackage;
  }
  if (DEBUG) {
    enzo::print(stdout, "TransportPhotonPackage: done initializing.\n");
    enzo::print(stdout, "counted {} packages\n", count);
  }

  Eint invalid_proc = 0;
  Eint bad_to_processor = 0;
  const Real LightCrossingTime = RadiativeTransferRayMaximumLength * (VelocityUnits) /
                                 (clight * RadiativeTransferPropagationSpeedFraction);
  const FLOAT EndTime = RadiativeTransferAdaptiveTimestep
                            ? (PhotonTime + LightCrossingTime)
                            : (PhotonTime + dtPhoton - enzo::coord_epsilon);
  if (MYPROC && DEBUG) {
    enzo::print(
        "RadiativeTransferRayMaximumLength = {:g}\t  RadiativeTransferPropagationSpeedFraction= "
        "{:g}\n",
        RadiativeTransferRayMaximumLength, RadiativeTransferPropagationSpeedFraction);
    enzo::print("LightCrossingTime = {:f}\n", LightCrossingTime);
  }

  const int inner_nt = enzo_omp::inner_threads();
  const bool use_inner_omp = (inner_nt > 1 && count >= 16);

  if (!use_inner_omp) {
    /* Fast serial path (also used when called from outer-grid OpenMP in EvolvePhotons) */
    grid *MoveToGrid = NULL;
    ListOfPhotonsToMove *MoveHead = *PhotonsToMove;
    PhotonPackageEntry *FPP_loc = this->FinishedPhotonPackages;
    PhotonPackageEntry *PausedPP_loc = this->PausedPhotonPackages;
    PP = this->PhotonPackages->NextPackage;
    Eint dcount = 0, tcount = 0, pcount = 0, trcount = 0;
    Eint AdvancePhotonPointer, DeleteMe, DeltaLevel, PauseMe;
    Eint prev_type = -1;

    while (PP != NULL) {
      if (PP->PreviousPackage == NULL)
        enzo::print("Bad package.\n");
      DeleteMe = FALSE;
      PauseMe = FALSE;
      MoveToGrid = NULL;
      AdvancePhotonPointer = TRUE;
      if (MYPROC && DEBUG) {
        if (prev_type != PP->Type) {
          enzo::print(stdout, "{}: Radiation type = {}\n", __FUNCTION__, PP->Type);
          prev_type = PP->Type;
        }
      }
      if ((PP->CurrentTime) < EndTime) {
        WalkPhotonPackage(&PP, &MoveToGrid, ParentGrid, CurrentGrid, Grids0, nGrids0, DeleteMe,
                          PauseMe, DeltaLevel, LightCrossingTime, LightSpeed, level,
                          MinimumPhotonFlux);
        tcount++;
      } else {
        SavedPP = PopPhoton(PP);
        PP = PP->NextPackage;
        InsertPhotonAfter(FPP_loc, SavedPP);
        AdvancePhotonPointer = FALSE;
      }

      if (PauseMe == TRUE) {
        this->RegridPausedPhotonPackage(&PP, ParentGrid, &MoveToGrid, DeltaLevel, DeleteMe,
                                        DomainWidth, LightSpeed);
        if (MoveToGrid == NULL && DeleteMe == FALSE) {
          SavedPP = PopPhoton(PP);
          PP = PP->NextPackage;
          InsertPhotonAfter(PausedPP_loc, SavedPP);
          AdvancePhotonPointer = FALSE;
        }
        pcount++;
      }

      if (DeleteMe == TRUE) {
        dcount++;
        PP = DeletePhotonPackage(PP);
        MoveToGrid = NULL;
      }

      if (MoveToGrid != NULL) {
        ListOfPhotonsToMove *NewEntry = new ListOfPhotonsToMove;
        NewEntry->NextPackageToMove = MoveHead->NextPackageToMove;
        MoveHead->NextPackageToMove = NewEntry;
        NewEntry->PhotonPackage = PP;
        NewEntry->FromGrid = CurrentGrid;
        NewEntry->ToGrid = MoveToGrid;
        NewEntry->ToGridNum = MoveToGrid->GetGridID();
        NewEntry->ToLevel = level + DeltaLevel;
        NewEntry->ToProcessor = MoveToGrid->ReturnProcessorNumber();
        NewEntry->PausedPhoton = PauseMe ? TRUE : FALSE;
        if (NewEntry->ToProcessor >= NumberOfProcessors || NewEntry->ToProcessor < 0) {
          PP->PrintInfo();
          invalid_proc = 1;
          bad_to_processor = NewEntry->ToProcessor;
          break;
        }
        if (PP->PreviousPackage != NULL)
          PP->PreviousPackage->NextPackage = PP->NextPackage;
        if (PP->NextPackage != NULL)
          PP->NextPackage->PreviousPackage = PP->PreviousPackage;
        trcount++;
      }

      if (AdvancePhotonPointer == TRUE)
        PP = PP->NextPackage;
    }
    this->NumberOfPhotonPackages -= dcount;
    if (DEBUG)
      enzo::print(
          stdout,
          "grid::TransportPhotonPackage[{}]: transported {} deleted {} paused {} moved {}\n",
          this->ID, tcount, dcount, pcount, trcount);
  } else {
    /* Dynamic work-stealing intra-grid OpenMP across initial photon packages
       (each thread drains a package and any 4-way split child rays it spawns). */
    std::vector<PhotonPackageEntry *> pkg_vec;
    pkg_vec.reserve(static_cast<std::size_t>(count));
    PP = this->PhotonPackages->NextPackage;
    while (PP != NULL) {
      pkg_vec.push_back(PP);
      PP = PP->NextPackage;
    }
    this->PhotonPackages->NextPackage = NULL;
    const Eint npkg = static_cast<Eint>(pkg_vec.size());

#ifdef _OPENMP
#pragma omp parallel num_threads(inner_nt)
#endif
    {
      grid *MoveToGrid = NULL;
      ListOfPhotonsToMove ThrMoveHead;
      ThrMoveHead.NextPackageToMove = NULL;
      ThrMoveHead.PhotonPackage = NULL;
      ThrMoveHead.FromGrid = NULL;
      ThrMoveHead.ToGrid = NULL;

      PhotonPackageEntry ThrRemHead;
      PhotonPackageEntry ThrFPPHead;
      PhotonPackageEntry ThrPausedHead;
      PhotonPackageEntry *RemPtr = &ThrRemHead;
      PhotonPackageEntry *FPP_loc = &ThrFPPHead;
      PhotonPackageEntry *PausedPP_loc = &ThrPausedHead;

      Eint dcount = 0, tcount = 0, pcount = 0, trcount = 0;

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 4)
#endif
      for (Eint idx = 0; idx < npkg; idx++) {
        PhotonPackageEntry MiniHead;
        PhotonPackageEntry *cur = pkg_vec[idx];
        MiniHead.NextPackage = cur;
        cur->PreviousPackage = &MiniHead;
        cur->NextPackage = NULL;

        PhotonPackageEntry *PPloc = MiniHead.NextPackage;
        PhotonPackageEntry *SavedLoc = NULL;
        while (PPloc != NULL) {
          Eint DeleteMe = FALSE;
          Eint PauseMe = FALSE;
          Eint DeltaLevel = 0;
          Eint AdvancePhotonPointer = TRUE;
          MoveToGrid = NULL;

          if ((PPloc->CurrentTime) < EndTime) {
            WalkPhotonPackage(&PPloc, &MoveToGrid, ParentGrid, CurrentGrid, Grids0, nGrids0,
                              DeleteMe, PauseMe, DeltaLevel, LightCrossingTime, LightSpeed, level,
                              MinimumPhotonFlux);
            tcount++;
          } else {
            SavedLoc = PopPhoton(PPloc);
            PPloc = PPloc->NextPackage;
            InsertPhotonAfter(FPP_loc, SavedLoc);
            AdvancePhotonPointer = FALSE;
          }

          if (PauseMe == TRUE) {
            this->RegridPausedPhotonPackage(&PPloc, ParentGrid, &MoveToGrid, DeltaLevel, DeleteMe,
                                            DomainWidth, LightSpeed);
            if (MoveToGrid == NULL && DeleteMe == FALSE) {
              SavedLoc = PopPhoton(PPloc);
              PPloc = PPloc->NextPackage;
              InsertPhotonAfter(PausedPP_loc, SavedLoc);
              AdvancePhotonPointer = FALSE;
            }
            pcount++;
          }

          if (DeleteMe == TRUE) {
            dcount++;
            PPloc = DeletePhotonPackage(PPloc);
            MoveToGrid = NULL;
          }

          if (MoveToGrid != NULL) {
            ListOfPhotonsToMove *NewEntry = new ListOfPhotonsToMove;
            NewEntry->NextPackageToMove = ThrMoveHead.NextPackageToMove;
            ThrMoveHead.NextPackageToMove = NewEntry;
            NewEntry->PhotonPackage = PPloc;
            NewEntry->FromGrid = CurrentGrid;
            NewEntry->ToGrid = MoveToGrid;
            NewEntry->ToGridNum = MoveToGrid->GetGridID();
            NewEntry->ToLevel = level + DeltaLevel;
            NewEntry->ToProcessor = MoveToGrid->ReturnProcessorNumber();
            NewEntry->PausedPhoton = PauseMe ? TRUE : FALSE;
            if (NewEntry->ToProcessor >= NumberOfProcessors || NewEntry->ToProcessor < 0) {
#ifdef _OPENMP
#pragma omp critical(transport_invalid_proc)
#endif
              {
                PPloc->PrintInfo();
                invalid_proc = 1;
                bad_to_processor = NewEntry->ToProcessor;
              }
              break;
            }
            if (PPloc->PreviousPackage != NULL)
              PPloc->PreviousPackage->NextPackage = PPloc->NextPackage;
            if (PPloc->NextPackage != NULL)
              PPloc->NextPackage->PreviousPackage = PPloc->PreviousPackage;
            trcount++;
          }

          if (AdvancePhotonPointer == TRUE)
            PPloc = PPloc->NextPackage;
        }

        if (MiniHead.NextPackage != NULL) {
          MergePhotonLists(RemPtr, MiniHead.NextPackage);
        }
      }

      if (DEBUG)
        enzo::print(
            stdout,
            "grid::TransportPhotonPackage[{}]: transported {} deleted {} paused {} moved {}\n",
            this->ID, tcount, dcount, pcount, trcount);

      ListOfPhotonsToMove *PM = ThrMoveHead.NextPackageToMove;
#ifdef _OPENMP
#pragma omp critical(transport_merge)
#endif
      {
        if (ThrRemHead.NextPackage != NULL)
          MergePhotonLists(this->PhotonPackages, ThrRemHead.NextPackage);
        if (ThrFPPHead.NextPackage != NULL)
          MergePhotonLists(this->FinishedPhotonPackages, ThrFPPHead.NextPackage);
        if (ThrPausedHead.NextPackage != NULL)
          MergePhotonLists(this->PausedPhotonPackages, ThrPausedHead.NextPackage);
        if (PM != NULL)
          MergePhotonMoveLists(*PhotonsToMove, PM);
        this->NumberOfPhotonPackages -= dcount;
      }
    }  // END parallel
  }

  if (invalid_proc) {
    ENZO_VFAIL("Grid {}, Invalid ToProcessor P{}", GridNum, bad_to_processor)
  }

  END_GRID_TIMER(2);

  TIMER_STOP("TransportPhotons");

#ifdef UNUSED
  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    if (HasRadiation == TRUE)
      break;
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      if (HasRadiation == TRUE)
        break;
      index = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
        if (BaryonField[kphHINum][index] > 0) {
          HasRadiation = TRUE;
          break;
        }
      }  // ENDFOR i
    }  // ENDFOR j
  }  // ENDFOR k
#endif /* UNUSED */

  // Debug xyz-axis for a unigrid 64^3 with a source in the corner.
#define NO_DEBUG_AXES
#ifdef DEBUG_AXES
  enzo::print("PHDebug(x): kph= {:g} {:g} {:g}, Nph = {:g} {:g} {:g}\n, HI = {:g} {:g} {:g}\n",
              BaryonField[kphHINum][14914], BaryonField[kphHINum][14915],
              BaryonField[kphHINum][14916], BaryonField[kphHeIINum][14914],
              BaryonField[kphHeIINum][14915], BaryonField[kphHeIINum][14916],
              BaryonField[HINum][14914], BaryonField[HINum][14915], BaryonField[HINum][14916]);
  enzo::print("PHDebug(y): kph= {:g} {:g} {:g}, Nph = {:g} {:g} {:g}\n, HI = {:g} {:g} {:g}\n",
              BaryonField[kphHINum][14983], BaryonField[kphHINum][15053],
              BaryonField[kphHINum][15123], BaryonField[kphHeIINum][14983],
              BaryonField[kphHeIINum][15053], BaryonField[kphHeIINum][15123],
              BaryonField[HINum][14983], BaryonField[HINum][15053], BaryonField[HINum][15123]);
  enzo::print("PHDebug(z): kph= {:g} {:g} {:g}, Nph = {:g} {:g} {:g}\n, HI = {:g} {:g} {:g}\n",
              BaryonField[kphHINum][19813], BaryonField[kphHINum][24713],
              BaryonField[kphHINum][29613], BaryonField[kphHeIINum][19813],
              BaryonField[kphHeIINum][24713], BaryonField[kphHeIINum][29613],
              BaryonField[HINum][19813], BaryonField[HINum][24713], BaryonField[HINum][29613]);
#endif /* DEBUG_AXES */

  return SUCCESS;
}
