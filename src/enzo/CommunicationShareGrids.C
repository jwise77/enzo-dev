/***********************************************************************
/
/  COMMUNICATION ROUTINE: SHARE GRIDS
/
/  written by: Greg Bryan
/  date:       December, 1997
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <string.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "mpi/EnzoMpi.h"

/* function prototypes */

int CommunicationShareGrids(HierarchyEntry *GridHierarchyPointer[], int NumberOfGrids,
                            int ShareParticles) {
  if (NumberOfProcessors == 1)
    return SUCCESS;

  /* Declarations. */

  struct PackedGrid {
    int Rank;
    int Dimension[MAX_DIMENSION];
    FLOAT LeftEdge[MAX_DIMENSION];
    FLOAT RightEdge[MAX_DIMENSION];
    int NumberOfParticles;
    int NumberOfStars;
    int NumberOfActiveParticles;
    int ParentNumber;
    int LocalReconstructionOrder;
    int ActiveGhostZones;
    int EffectiveGhostZones;
  };
  int i;

  /* Count the subgrids on this processor. */

  int GridsToSend = 0;
  HierarchyEntry *Temp;
  for (i = 0; i < NumberOfGrids; i++) {
    Temp = GridHierarchyPointer[i]->NextGridNextLevel;
    while (Temp != NULL) {
      GridsToSend++;
      Temp = Temp->NextGridThisLevel;
    }
  }

  //  printf("ShareGrids (%" ISYM"): NumberOfGrids = %" ISYM" GridsToSend = %" ISYM"\n",
  //	 MyProcessorNumber, NumberOfGrids, GridsToSend);

  /* Allocate an array of packed subgrids and fill it out. */

  int Counter = 0;
  PackedGrid *SendList = NULL;
  if (GridsToSend > 0) {
    SendList = new PackedGrid[GridsToSend];
    for (i = 0; i < NumberOfGrids; i++) {
      Temp = GridHierarchyPointer[i]->NextGridNextLevel;
      while (Temp != NULL) {
        Temp->GridData->ReturnGridInfo(&SendList[Counter].Rank, SendList[Counter].Dimension,
                                       SendList[Counter].LeftEdge, SendList[Counter].RightEdge);
        if (ShareParticles == TRUE) {
          SendList[Counter].NumberOfParticles = Temp->GridData->ReturnNumberOfParticles();
          SendList[Counter].NumberOfStars = Temp->GridData->ReturnNumberOfStars();
          SendList[Counter].NumberOfActiveParticles =
              Temp->GridData->ReturnNumberOfActiveParticles();
        } else {
          SendList[Counter].NumberOfParticles = 0;
          SendList[Counter].NumberOfStars = 0;
          SendList[Counter].NumberOfActiveParticles = 0;
        }
        SendList[Counter].LocalReconstructionOrder = Temp->GridData->GetLocalReconstructionOrder();
        SendList[Counter].ActiveGhostZones = Temp->GridData->GetActiveGhostZones();
        SendList[Counter].EffectiveGhostZones = Temp->GridData->GetEffectiveGhostZones();
        SendList[Counter++].ParentNumber = i;
        Temp = Temp->NextGridThisLevel;
      }
    }
  }

  /* Allocate the array to receive subgrids. */

  PackedGrid *SharedList = NULL;
  int NumberOfSharedGrids = 0;

#ifdef USE_MPI

  // Rank-symmetric single-owner fast path: when every parent grid in GridHierarchyPointer
  // belongs to the same rank `sole_owner` (e.g., GPU-consolidated deep levels L8..L12),
  // broadcast count + up to 32 inline PackedGrids in ONE stack-allocated MPI_Bcast instead
  // of MPI_Allgather + MPI_Allgatherv + 5 heap allocations.
  int sole_owner = -1;
  if (NumberOfGrids > 0) {
    const int p0 = GridHierarchyPointer[0]->GridData->ReturnProcessorNumber();
    bool all_same = (p0 >= 0 && p0 < NumberOfProcessors);
    for (i = 1; i < NumberOfGrids; i++) {
      if (GridHierarchyPointer[i]->GridData->ReturnProcessorNumber() != p0) {
        all_same = false;
        break;
      }
    }
    if (all_same) {
      sole_owner = p0;
    }
  }

  constexpr int kInlineBcastMax = 32;
  struct SingleOwnerSharePacket {
    int count;
    PackedGrid grids[kInlineBcastMax];
  };
  SingleOwnerSharePacket inline_pkt{};
  bool used_inline_shared = false;

#ifdef MPI_INSTRUMENTATION
  starttime = MPI_Wtime();
#endif

  /* Thread-safe registered MPI data type for PackedGrid. */
  const MPI_Datatype MPI_PackedGrid = enzo::mpi::contiguous_type<PackedGrid>();

  if (sole_owner >= 0) {
    if (MyProcessorNumber == sole_owner) {
      inline_pkt.count = GridsToSend;
      const int n_inline = (GridsToSend < kInlineBcastMax) ? GridsToSend : kInlineBcastMax;
      if (n_inline > 0) {
        memcpy(inline_pkt.grids, SendList, static_cast<size_t>(n_inline) * sizeof(PackedGrid));
      }
    }
    MPI_Bcast(&inline_pkt, static_cast<int>(sizeof(SingleOwnerSharePacket)), MPI_BYTE, sole_owner,
              MPI_COMM_WORLD);
    NumberOfSharedGrids = inline_pkt.count;
    if (NumberOfSharedGrids <= kInlineBcastMax) {
      SharedList = inline_pkt.grids;
      used_inline_shared = true;
    } else {
      SharedList = new PackedGrid[NumberOfSharedGrids];
      memcpy(SharedList, inline_pkt.grids,
             static_cast<size_t>(kInlineBcastMax) * sizeof(PackedGrid));
      const int rem = NumberOfSharedGrids - kInlineBcastMax;
      if (MyProcessorNumber == sole_owner) {
        memcpy(SharedList + kInlineBcastMax, SendList + kInlineBcastMax,
               static_cast<size_t>(rem) * sizeof(PackedGrid));
      }
      MPI_Bcast(SharedList + kInlineBcastMax, rem, MPI_PackedGrid, sole_owner, MPI_COMM_WORLD);
    }
  } else {
    int *SharedListCount = new int[NumberOfProcessors];
    int *MPI_SharedListCount = new int[NumberOfProcessors];
    int *MPI_SharedListDisplacements = new int[NumberOfProcessors];

    // Blocking MPI_Allgather avoids libnbc MPI_Iallgather latency on small counts.
    MPI_Allgather(&GridsToSend, 1, enzo::mpi_type<int>(), SharedListCount, 1,
                  enzo::mpi_type<int>(), MPI_COMM_WORLD);

    /* Allocate buffers and generated displacement list. */

    for (i = 0; i < NumberOfProcessors; i++) {
      MPI_SharedListDisplacements[i] = NumberOfSharedGrids;
      NumberOfSharedGrids += SharedListCount[i];
      MPI_SharedListCount[i] = SharedListCount[i];
    }
    SharedList = new PackedGrid[NumberOfSharedGrids];

    /* Perform sharing operation. */

    const int Sendcount = GridsToSend;

    MPI_Allgatherv(SendList, Sendcount, MPI_PackedGrid, SharedList, MPI_SharedListCount,
                   MPI_SharedListDisplacements, MPI_PackedGrid, MPI_COMM_WORLD);

    delete[] SharedListCount;
    delete[] MPI_SharedListCount;
    delete[] MPI_SharedListDisplacements;
  }

#ifdef MPI_INSTRUMENTATION
  endtime = MPI_Wtime();
  timer[13] += endtime - starttime;
  counter[13]++;
  GlobalCommunication += endtime - starttime;
  CommunicationTime += endtime - starttime;
#endif /* MPI_INSTRUMENTATION */

#endif /* USE_MPI */

  /* Unpack the subgrids. */

  HierarchyEntry *PreviousGrid = NULL, *ThisGrid, *SubgridParent;
  for (i = 0; i < NumberOfSharedGrids; i++) {
    /* If this subgrid has a parent not on this processor, then allocate it. */

    SubgridParent = GridHierarchyPointer[SharedList[i].ParentNumber];
    if (SubgridParent->GridData->ReturnProcessorNumber() != MyProcessorNumber) {
      /* create hierarchy entry */

      ThisGrid = new HierarchyEntry;

      /* set hierarchy values */

      if (PreviousGrid != NULL)
        if (PreviousGrid->ParentGrid != SubgridParent)
          PreviousGrid = NULL;

      if (PreviousGrid == NULL)
        SubgridParent->NextGridNextLevel = ThisGrid;
      else
        PreviousGrid->NextGridThisLevel = ThisGrid;
      ThisGrid->NextGridNextLevel = NULL;
      ThisGrid->NextGridThisLevel = NULL;
      ThisGrid->ParentGrid = SubgridParent;
      PreviousGrid = ThisGrid;

      /* create new grid */

      ThisGrid->GridData = new grid;

      /* set some the new grid's properties (rank, field types, etc.)
	 based on the current grid */

      ThisGrid->GridData->InheritProperties(SubgridParent->GridData);
      ThisGrid->GridData->SetLocalReconstructionOrder(SharedList[i].LocalReconstructionOrder);
      ThisGrid->GridData->SetActiveGhostZones(SharedList[i].ActiveGhostZones);
      ThisGrid->GridData->SetEffectiveGhostZones(SharedList[i].EffectiveGhostZones);

      /* Set the new grid's positional parameters.
         (The zero indicates there are no particles (for now). */

      ThisGrid->GridData->PrepareGrid(SharedList[i].Rank, SharedList[i].Dimension,
                                      SharedList[i].LeftEdge, SharedList[i].RightEdge, 0);

      if (ShareParticles == TRUE) {
        ThisGrid->GridData->SetNumberOfParticles(SharedList[i].NumberOfParticles);
        ThisGrid->GridData->SetNumberOfStars(SharedList[i].NumberOfStars);
        ThisGrid->GridData->SetNumberOfActiveParticles(SharedList[i].NumberOfActiveParticles);
      }

      if (SubgridParent != NULL && ShareParticles == TRUE) {
        SubgridParent->GridData->SetNumberOfParticles(
            SubgridParent->GridData->ReturnNumberOfParticles() - SharedList[i].NumberOfParticles);
        SubgridParent->GridData->SetNumberOfStars(SubgridParent->GridData->ReturnNumberOfStars() -
                                                  SharedList[i].NumberOfStars);
        SubgridParent->GridData->SetNumberOfActiveParticles(
            SubgridParent->GridData->ReturnNumberOfActiveParticles() -
            SharedList[i].NumberOfActiveParticles);

      }  // ENDIF parent exists and sharing particles/stars

      ThisGrid->GridData->SetProcessorNumber(SubgridParent->GridData->ReturnProcessorNumber());
    }
  }  // end: loop over shared grids

  /* CleanUp. */

  delete[] SendList;
#ifdef USE_MPI
  if (!used_inline_shared) {
    delete[] SharedList;
  }
#else
  delete[] SharedList;
#endif

  return SUCCESS;
}
