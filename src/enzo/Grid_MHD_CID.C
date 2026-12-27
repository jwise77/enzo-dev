/***********************************************************************
/
/  GRID CLASS (COMPUTES INTERPOLATION DERIVATIVES)
/
/  written by: David Collins
/  date:       2004-2013
/  modified1:
/
/  PURPOSE:  The divergence free interpolation of Balsara 2001 requires
/            not only the parent grid, but also the values from the existing
/            fine grids at a given point.  This computes the derivatives 
/            used in the interpolation, saving the finest derivative available.
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <stdio.h>
#include "ErrorExceptions.h"
#include <math.h>
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "fortran.def"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "mpi/EnzoMpiExchange.h"

extern "C" void FORTRAN_NAME(copy3d)(Real *source, Real *dest, int *sdim1, int *sdim2, int *sdim3,
                                     int *ddim1, int *ddim2, int *ddim3, int *sstart1, int *sstart2,
                                     int *sstart3, int *dstart1, int *dstart2, int *dstart3);

extern "C" void FORTRAN_NAME(mhd_interpolate)(
    Real *parentx, Real *parenty, Real *parentz, int parentdim[], int refine[], Real *childx,
    Real *childy, Real *childz, int childdim[], int childstart[], int refinedim[], Real *otherbx,
    Real *otherby, Real *otherbz, int otherdim[], int otherstart[], Real *DyBx, Real *DzBx,
    Real *DyzBx, Real *DxBy, Real *DzBy, Real *DxzBy, Real *DxBz, Real *DyBz, Real *DxyBz,
    int *DBxFlag, int *DByFlag, int *DBzFlag, FLOAT *cellsizex, FLOAT *cellsizey, FLOAT *cellsizez,
    int *face, int *step, int *counter);

// Register a deferred MPI receive callback on tag 24 for InterpolateFieldValues when
// USE_MPI is active. Marks parallel_safe false for RandomForcing or MHD-CT because those
// paths share non-thread-safe state across grid pairs.
void StageInterpolateFieldValuesReceive([[maybe_unused]] grid *child, [[maybe_unused]] grid *parent,
                                        [[maybe_unused]] LevelHierarchyEntry *old_fine_level,
                                        [[maybe_unused]] TopGridData *meta_data) {
#ifdef USE_MPI
  const bool par_safe = (!RandomForcing && !enzo::hydro::is_mhd_ct(HydroMethod));
  enzo::mpi::stage_grid_receive(
      child, parent, 24, par_safe, /*g2_readonly=*/false,
      [child, parent, old_fine_level, meta_data](fluxes **[], int[], TopGridData *) -> int {
        return child->InterpolateFieldValues(parent, old_fine_level, meta_data);
      });
#endif
}

// Run Step 2 of Balsara (2001) divergence-free magnetic-field prolongation after all
// OldFineLevel derivative contributions have been accumulated by MHD_CID. Checks for NaNs
// and MHD_DCheck violations, copies prolonged staggered MagneticField faces into grid
// storage at MHDProlongOffset, releases temporary buffers, recenters B, and restores
// dual-energy consistency. No-op unless MHDProlongActive; host-only on owning rank.
int grid::MHD_ProlongFinalize(void) {
  if (!MHDProlongActive) {
    return SUCCESS;
  }

  int Zero = 0;
  int ZeroVector[MAX_DIMENSION] = {0, 0, 0};
  int One[3] = {1, 1, 1};
  Real dummy_val = Real(1.0);
  int MHDParentTempSize[3] = {1, 1, 1};
  int MHDChildTempDims[3][3];
  int MHDChildTempSize[3] = {1, 1, 1};

  // Compute staggered parent/child temp extents (+1 along each component's normal axis).
  for (int field = 0; field < 3; ++field) {
    for (int dim = 0; dim < 3; ++dim) {
      const int pdim = MHDParentTempPermanent[dim] + MHDAdd[field][dim];
      MHDChildTempDims[field][dim] = MHDProlongTempDim[dim] + MHDAdd[field][dim];
      MHDParentTempSize[field] *= pdim;
      MHDChildTempSize[field] *= MHDChildTempDims[field][dim];
    }
  }

  if (MHD_DCheck(MHDProlongTempDim, "2") == FAIL) {
    ENZO_FAIL("Error: fail at second MHD_DCheck, after MHD_CID");
  }

  for (int field = 0; field < 3; ++field) {
    for (int i = 0; i < MHDParentTempSize[field]; ++i) {
      if (MHDParentTemp[field][i] != MHDParentTemp[field][i]) {
        enzo::print(stderr, "MHDParentTemp nan \n");
      }
    }
    for (int i = 0; i < MHDChildTempSize[field]; ++i) {
      if (MHDChildTemp[field][i] != MHDChildTemp[field][i]) {
        enzo::print(stderr, "Error: nan. in MHDCHildTemp\n");
      }
    }
  }

  // Step = 2 applies Balsara (2001) reconstruction using accumulated transverse derivatives
  // (DyBx..DxyBz) and fine-grid validity flags (DBxFlag..DBzFlag).
  int Step = 2;
  int mhd_interpolate_face = 0;
  FORTRAN_NAME(mhd_interpolate)(
      MHDParentTemp[0], MHDParentTemp[1], MHDParentTemp[2], MHDParentTempPermanent,
      MHDRefinementFactors, MHDChildTemp[0], MHDChildTemp[1], MHDChildTemp[2], MHDProlongTempDim,
      ZeroVector, MHDProlongTempDim, &dummy_val, &dummy_val, &dummy_val, One, One, DyBx, DzBx,
      DyzBx, DxBy, DzBy, DxzBy, DxBz, DyBz, DxyBz, DBxFlag, DByFlag, DBzFlag, &ParentDx, &ParentDy,
      &ParentDz, &mhd_interpolate_face, &Step, &Step);

  for (int field = 0; field < 3; ++field) {
    for (int i = 0; i < MHDChildTempSize[field]; ++i) {
      if (MHDChildTemp[field][i] != MHDChildTemp[field][i]) {
        enzo::print(stderr, "Nan in MHDChildTemp\n");
      }
    }
  }

  if (MHD_DCheck(MHDProlongTempDim, "I can't believe this thing doesnt work") == FAIL) {
    ENZO_FAIL("Failure in MHD_DCheck");
  }

  // Free derivative workspaces, copy prolonged faces into MagneticField at
  // MHDProlongOffset, recenter B to cell centers, and restore dual-energy consistency.
  MHD_ProlongFree();

  for (int field = 0; field < 3; ++field) {
    FORTRAN_NAME(copy3d)(MHDChildTemp[field], this->MagneticField[field], MHDChildTempDims[field],
                         MHDChildTempDims[field] + 1, MHDChildTempDims[field] + 2,
                         MagneticDims[field], MagneticDims[field] + 1, MagneticDims[field] + 2,
                         &Zero, &Zero, &Zero, MHDProlongOffset, MHDProlongOffset + 1,
                         MHDProlongOffset + 2);
    delete[] MHDParentTemp[field];
    MHDParentTemp[field] = NULL;
    delete[] MHDChildTemp[field];
    MHDChildTemp[field] = NULL;
  }
  MHDProlongActive = false;

  int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }
  const bool is_rk_uct = enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method);
  const bool preserve_te = !DualEnergyFormalism && (ProperNestingBufferZones != 0 || is_rk_uct) &&
                           (is_rk_uct || MHDCTUseSpecificEnergy != FALSE);
  if (this->CenterMagneticField(NULL, NULL, preserve_te) == FAIL) {
    ENZO_FAIL("error with CenterMagneticField");
  }
  if (DualEnergyFormalism) {
    if (this->RestoreEnergyConsistency(ENTIRE_REGION) == FAIL) {
      ENZO_FAIL("Error in grid->RestoreEnergyConsistency.");
    }
  }
  return SUCCESS;
}

//MHD_ Calculate Interpolation Derivatives
int grid::MHD_CIDWorker(grid *OldFineGrid, FLOAT EdgeOffset[MAX_DIMENSION]) {
  if (MyProcessorNumber == ProcessorNumber &&
      CommunicationDirection != COMMUNICATION_POST_RECEIVE) {
    this->RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
  }
  //This is a flag for the interpolator.  Step = 1 tells mhd_interpolate to only take derivatives
  //don't actually interpolate.
  int Step = 1, ver = FALSE, ver2 = FALSE, Overlap, dim, i, OnlyOneFace, field;
  int Start[MAX_DIMENSION], End[MAX_DIMENSION];
  int StartOther[MAX_DIMENSION], Dim[MAX_DIMENSION];
  int OtherDim[MAX_DIMENSION];

  FLOAT GridLeft[MAX_DIMENSION], GridRight[MAX_DIMENSION], Some;
  FLOAT OverlapLeft, OverlapRight;

  char Label[30] = "MHD_CID";

  int Offset[MAX_DIMENSION] = {0, 0, 0};
  int TempDim[MAX_DIMENSION] = {1, 1, 1};

  for (dim = 0; dim < GridRank; dim++) {
    Offset[dim] = MHDProlongOffset[dim];
    TempDim[dim] = MHDProlongTempDim[dim];
  }
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    Start[dim] = 0;
    End[dim] = 0;
    StartOther[dim] = 0;
    OtherDim[dim] = 1;
  }

  OnlyOneFace = -1;
  Overlap = TRUE;

  //Overlap will be changed during this loop, so it's important to check at the beginning.
  for (dim = 0; dim < GridRank; dim++) {
    if (Overlap == TRUE) {
      //Calculate left and right edge of the entire New Fine Grid Expanded.
      //The expansion generalizes the interpolation to any refinement level,
      //eliminating the need to re-allign ghost zones that might not line up.
      //
      //EdgeOffset is the ammount this grid has been 'periodically shifted.'
      GridLeft[dim] = CellLeftEdge[dim][0] - CellWidth[dim][0] * Offset[dim] + EdgeOffset[dim];
      GridRight[dim] = CellLeftEdge[dim][GridDimension[dim] - 1] +
                       CellWidth[dim][GridDimension[dim] - 1] * (1 + Offset[dim]) + EdgeOffset[dim];

      //"Some" is to make the ensuing floating point logic more rigorous.
      //Just comparing two floats for equality is a dumb idea, but there's no native
      //global integer position for the grid boundaries.

      Some = 0.1 * CellWidth[dim][0];

      if (GridLeft[dim] > OldFineGrid->GridRightEdge[dim] + Some) {
        Overlap = FALSE;
        if (ver == TRUE)
          enzo::print(stderr, "MHD_CID: left too right ({} {:f} {:f} {:f})\n", dim, GridLeft[dim],
                      OldFineGrid->GridRightEdge[dim], Some);
      }

      if (GridRight[dim] < OldFineGrid->GridLeftEdge[dim] - Some) {
        Overlap = FALSE;
        if (ver == TRUE)
          enzo::print(stderr, "MHD_CID: right too left ({} {:f} {:f} {:f})\n", dim, GridRight[dim],
                      OldFineGrid->GridLeftEdge[dim], Some);
      }

      if (fabs(GridLeft[dim] - OldFineGrid->GridRightEdge[dim]) < Some) {
        if (OnlyOneFace == -1)
          OnlyOneFace = dim;
        else {
          if (ver == TRUE)
            enzo::print(stderr, "PFG: too many faces: {}, {}\n", OnlyOneFace, dim);
          Overlap = FALSE;
        }
      }

      if (fabs(GridRight[dim] - OldFineGrid->GridLeftEdge[dim]) < Some) {
        if (OnlyOneFace == -1)
          OnlyOneFace = 10 + dim;
        else {
          if (ver == TRUE)
            enzo::print(stderr, "PFG: too many faces: {}, {}\n", OnlyOneFace, dim);
          Overlap = FALSE;
        }
      }

      // Clearly the code has gotten this far, so some prolonging must happen.

      //
      // Compute the start and stop indices of the overlapping region.
      //

      //initialize
      Start[dim] = 0;
      End[dim] = 0;
      StartOther[dim] = 0;
      OtherDim[dim] = 1;

      //Determine position in Spatial coordinates
      OverlapLeft = enzo::max(GridLeft[dim], OldFineGrid->GridLeftEdge[dim]);
      OverlapRight = enzo::min(GridRight[dim], OldFineGrid->GridRightEdge[dim]);

      //convert to GridCoordinates
      Start[dim] = enzo::nint((OverlapLeft - GridLeft[dim]) / CellWidth[dim][0]);
      End[dim] = enzo::nint((OverlapRight - GridLeft[dim]) / CellWidth[dim][0]) - 1;

      if (End[dim] - Start[dim] < 0) {
        if (ver == TRUE)
          enzo::print(stderr, "PFG: End < Start\n");

        Overlap = FALSE;
      }

      if (ver == TRUE)
        enzo::print(stderr, "MHD_CID:     dim {} OverlapLeft {:f} OverlapRight {:f} Ss {} {}\n",
                    dim, 16 * OverlapLeft, 16 * OverlapRight, Start[dim], End[dim]);

      StartOther[dim] =
          enzo::nint((OverlapLeft - OldFineGrid->CellLeftEdge[dim][0]) / CellWidth[dim][0]);

      //This is more than just simplification: if the two grids aren't on the same processor,
      //only the relevant information is coppied.  OtherDim must reflect that.
      OtherDim[dim] = OldFineGrid->GridDimension[dim];

    }  //Overlap == TRUE
  }  // dim<3

  //If there's no overlap, get out of this damned loop.
  if (Overlap == FALSE) {
    if (ver == TRUE)
      enzo::print(stderr, "MHD_CID: continuing.  No overlap.\n");
    return SUCCESS;
  }

  for (dim = 0; dim < MAX_DIMENSION; dim++)
    Dim[dim] = End[dim] - Start[dim] + 1;  //dcf

  // Communicate cross-rank OldFineGrid slice via non-blocking 3-phase ExchangeContext.
  if (ProcessorNumber != OldFineGrid->ProcessorNumber) {
#ifdef USE_MPI
    if (CommunicationDirection == COMMUNICATION_POST_RECEIVE &&
        MyProcessorNumber == ProcessorNumber) {
      enzo::mpi::stage_grid_edge_offset_receive(
          this, OldFineGrid, EdgeOffset, GridRank, 25, /*parallel_safe=*/false,
          /*g2_readonly=*/false, [](grid *self, grid *other, FLOAT eo[3]) -> int {
            return self->MHD_CIDWorker(other, eo);
          });
    }
#endif
    OldFineGrid->CommunicationSendRegion(OldFineGrid, ProcessorNumber, ALL_FIELDS, NEW_ONLY,
                                         StartOther, Dim);
    if (CommunicationDirection == COMMUNICATION_POST_RECEIVE ||
        CommunicationDirection == COMMUNICATION_SEND) {
      return SUCCESS;
    }
    for (dim = 0; dim < GridRank; dim++) {
      OtherDim[dim] = Dim[dim];
      StartOther[dim] = 0;
    }
  } else if (MyProcessorNumber == OldFineGrid->ProcessorNumber) {
    OldFineGrid->RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadOnly);
  }

  //The processor that doesn't have ThisGrid has nothing else to do.

  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  //Oh yeah, in my notation "Left" and "Right" refer to the "other" grid
  int ProlongStart[3], ProlongStartOther[3], ProlongDim[3] = {1, 1, 1}, Face = -12;
  int Prolong = FALSE;

  for (int Looper = 1; Looper <= 6; Looper++) {
    Prolong = FALSE;
    switch (Looper) {
      case 1:

        //This is the important flag.

        if (OnlyOneFace == -1 || OnlyOneFace == 0)
          if (Start[0] > 0) {
            for (i = 0; i < 3; i++) {
              ProlongStart[i] = Start[i];
              ProlongDim[i] = End[i] - Start[i] + 1;
              ProlongStartOther[i] = StartOther[i];
            }

            ProlongDim[0] = 2;
            ProlongStart[0] -= 2;
            Face = -1;

            Prolong = TRUE;
          }  //x left

        break;

      // +x face (Face = -2): 2-cell derivative strip right of End[0]; other starts past Dim.
      case 2:
        if (OnlyOneFace == -1 || OnlyOneFace == 10)
          if (End[0] < GridDimension[0] - 1) {
            if (ver2 == TRUE)
              enzo::print(stderr, "Prolong x r {}\n", Label);

            for (i = 0; i < 3; i++) {
              ProlongStart[i] = Start[i];
              ProlongStartOther[i] = StartOther[i];
              ProlongDim[i] = End[i] - Start[i] + 1;
            }

            ProlongDim[0] = 2;
            ProlongStart[0] = End[0] + 1;
            ProlongStartOther[0] = StartOther[0] + Dim[0];
            Face = -2;
            Prolong = TRUE;
          }  //x Right

        break;

      // -y / +y faces (Face = -3, -4): 2-cell derivative strips along y, gated by OnlyOneFace.
      case 3:
        if (OnlyOneFace == -1 || OnlyOneFace == 1)
          if (Start[1] > 0) {
            if (ver2 == TRUE)
              enzo::print(stderr, "Prolong y l {}\n", Label);

            for (i = 0; i < 3; i++) {
              ProlongStart[i] = Start[i];
              ProlongDim[i] = End[i] - Start[i] + 1;
              ProlongStartOther[i] = StartOther[i];
            }

            ProlongDim[1] = 2;
            ProlongStart[1] -= 2;
            Face = -3;

            Prolong = TRUE;
          }  //Y left

        break;

      case 4:
        if (OnlyOneFace == -1 || OnlyOneFace == 11)
          if (End[1] < GridDimension[1] - 1) {
            if (ver2 == TRUE)
              enzo::print(stderr, "Prolong y r {}\n", Label);

            for (i = 0; i < 3; i++) {
              ProlongStart[i] = Start[i];
              ProlongStartOther[i] = StartOther[i];
              ProlongDim[i] = End[i] - Start[i] + 1;
            }

            ProlongDim[1] = 2;
            ProlongStart[1] = End[1] + 1;
            ProlongStartOther[1] = StartOther[1] + Dim[1];
            Face = -4;
            Prolong = TRUE;
          }  //Y right

        break;

      // -z / +z faces (Face = -5, -6): 2-cell derivative strips along z, gated by OnlyOneFace.
      case 5:
        if (OnlyOneFace == -1 || OnlyOneFace == 2)
          if (Start[2] > 0) {
            if (ver2 == TRUE)
              enzo::print(stderr, "Prolong z l {}\n", Label);

            for (i = 0; i < 3; i++) {
              ProlongStart[i] = Start[i];
              ProlongDim[i] = End[i] - Start[i] + 1;
              ProlongStartOther[i] = StartOther[i];
            }

            ProlongDim[2] = 2;
            ProlongStart[2] -= 2;
            Face = -5;

            Prolong = TRUE;
          }  //Z left

        break;

      case 6:
        if (OnlyOneFace == -1 || OnlyOneFace == 12)
          if (End[2] < GridDimension[2] - 1) {
            if (ver2 == TRUE)
              enzo::print(stderr, "Prolong z r {}\n", Label);

            for (i = 0; i < 3; i++) {
              ProlongStart[i] = Start[i];
              ProlongStartOther[i] = StartOther[i];
              ProlongDim[i] = End[i] - Start[i] + 1;
            }

            //Yes, the value for prolongstartother is correct.  It's a magneticfield.
            ProlongDim[2] = 2;
            ProlongStart[2] = End[2] + 1;
            ProlongStartOther[2] = StartOther[2] + Dim[2];
            Face = -6;
            Prolong = TRUE;
          }  //Z right

        break;

      default:
        break;

    }  //switch

    if (Prolong == TRUE) {
      Step = 1;

      FORTRAN_NAME(mhd_interpolate)(
          this->MHDParentTemp[0], this->MHDParentTemp[1], this->MHDParentTemp[2],
          this->MHDParentTempPermanent, this->MHDRefinementFactors, MagneticField[0],
          MagneticField[1], MagneticField[2], TempDim, ProlongStart, ProlongDim,
          OldFineGrid->MagneticField[0], OldFineGrid->MagneticField[1],
          OldFineGrid->MagneticField[2], OtherDim, ProlongStartOther, DyBx, DzBx, DyzBx, DxBy, DzBy,
          DxzBy, DxBz, DyBz, DxyBz, DBxFlag, DByFlag, DBzFlag, &this->ParentDx, &this->ParentDy,
          &this->ParentDz, &Face, &Step, &Step);

      char oot[30];
      enzo::format_to_buf(oot, "CID, loop {}", Looper);
    }

  }  //Loop

  // 10/4: the copy to the smaller grid will go here.
  //Remove this delete.
  // set "OffProcessorHasRegion = TRUE "
  if (MyProcessorNumber != OldFineGrid->ProcessorNumber) {
    for (field = 0; field < OldFineGrid->NumberOfBaryonFields; field++) {
      OldFineGrid->FreeBaryonFieldSlot(field);
    }

    for (field = 0; field < 3; field++) {
      OldFineGrid->FreeMagneticFieldSlot(field);
    }
  }

  if (ver == TRUE)
    enzo::print(stderr, "MHD_CID: OldFineLevel \n");
  return SUCCESS;
}

// Compute refinement factors, sub-cell Offset, and parent-aligned TempDim between this
// grid and ParentGrid, then delegate to MHD_CID() to gather Balsara (2001) derivatives
// from OldFineLevel. No-op for non-MHD-CT solvers or null ParentGrid/OldFineLevel.
int grid::MHD_CIDFromParent(LevelHierarchyEntry *OldFineLevel, grid *ParentGrid,
                            TopGridData *MetaData) {
  if (enzo::hydro::is_mhd_ct(HydroMethod) != TRUE || OldFineLevel == NULL || ParentGrid == NULL) {
    return SUCCESS;
  }
  int Offset[MAX_DIMENSION] = {0, 0, 0};
  int TempDim[MAX_DIMENSION] = {1, 1, 1};
  int Refinement[MAX_DIMENSION] = {1, 1, 1};
  ParentGrid->ComputeRefinementFactors(this, Refinement);
  for (int dim = 0; dim < GridRank; ++dim) {
    int sidx =
        enzo::nint((CellLeftEdge[dim][0] - ParentGrid->CellLeftEdge[dim][0]) / CellWidth[dim][0]);
    int eidx =
        enzo::nint((CellLeftEdge[dim][GridDimension[dim] - 1] +
                    CellWidth[dim][GridDimension[dim] - 1] - ParentGrid->CellLeftEdge[dim][0]) /
                   CellWidth[dim][0]) -
        1;
    Offset[dim] = sidx - int(sidx / Refinement[dim]) * Refinement[dim];
    sidx = int(sidx / Refinement[dim]) * Refinement[dim];
    eidx = (int(eidx / Refinement[dim]) + 1) * Refinement[dim] - 1;
    TempDim[dim] = eidx - sidx + 1;
  }
  return this->MHD_CID(OldFineLevel, MetaData, Offset, TempDim, Refinement);
}

// Cache prolongation geometry (Offset, TempDim, Refinement) on this grid and sweep
// OldFineLevel grids participating in the current CommunicationDirection phase to compute
// Balsara (2001) fine-grid interpolation derivatives via MHD_CIDWorker(). Tests both
// zero-shift overlaps and periodic images via CheckForOverlap(). No-op unless MHD-CT.
int grid::MHD_CID(LevelHierarchyEntry *OldFineLevel, TopGridData *MetaData, int Offset[],
                  int TempDim[], int Refinement[]) {
  if (enzo::hydro::is_mhd_ct(HydroMethod) != TRUE)
    return SUCCESS;

  grid *OldFineGrid;
  LevelHierarchyEntry *OldFineLevelIterator = OldFineLevel;

  int ver = FALSE;

  int dim;

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    MHDProlongOffset[dim] = (dim < GridRank) ? Offset[dim] : 0;
    MHDProlongTempDim[dim] = (dim < GridRank) ? TempDim[dim] : 1;
    MHDRefinementFactors[dim] = (dim < GridRank) ? Refinement[dim] : 1;
  }

  if (ver == TRUE)
    enzo::print(stderr, "MHD_CID: Offset {} {} {}\n", Offset[0], Offset[1], Offset[2]);
  if (ver == TRUE)
    enzo::print(stderr, "MHD_CID: TempDim {} {} {}\n", TempDim[0], TempDim[1], TempDim[2]);
  if (ver == TRUE)
    enzo::print(stderr, "MHD_CID: Refinement {} {} {}\n", Refinement[0], Refinement[1],
                Refinement[2]);
  if (ver == TRUE)
    enzo::print(stderr, "MHD_CID: MHDParentTempPermanent {} {} {}\n", MHDParentTempPermanent[0],
                MHDParentTempPermanent[1], MHDParentTempPermanent[2]);

  // Filter OldFineLevel grids to pairs participating in the current MPI exchange phase
  // (POST_RECEIVE/RECEIVE on destination rank, SEND on source rank).
  while (OldFineLevelIterator != NULL) {
    OldFineGrid = OldFineLevelIterator->GridData;

    if (OldFineGrid == NULL) {
      OldFineLevelIterator = OldFineLevelIterator->NextGridThisLevel;
      continue;
    }

    if (MyProcessorNumber != ProcessorNumber && MyProcessorNumber != OldFineGrid->ProcessorNumber) {
      OldFineLevelIterator = OldFineLevelIterator->NextGridThisLevel;
      continue;
    }

    if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
      if (MyProcessorNumber != ProcessorNumber || OldFineGrid->ProcessorNumber == ProcessorNumber) {
        OldFineLevelIterator = OldFineLevelIterator->NextGridThisLevel;
        continue;
      }
    } else if (CommunicationDirection == COMMUNICATION_SEND) {
      if (MyProcessorNumber != OldFineGrid->ProcessorNumber) {
        OldFineLevelIterator = OldFineLevelIterator->NextGridThisLevel;
        continue;
      }
    } else if (CommunicationDirection == COMMUNICATION_RECEIVE) {
      if (MyProcessorNumber != ProcessorNumber) {
        OldFineLevelIterator = OldFineLevelIterator->NextGridThisLevel;
        continue;
      }
    }

    // Gather derivatives from direct overlap and all periodic boundary images.
    FLOAT PeriodicOffset[3] = {0, 0, 0};
    this->MHD_CIDWorker(OldFineGrid, PeriodicOffset);

    if (this->CheckForOverlap(
            OldFineGrid, MetaData->LeftFaceBoundaryCondition,
            MetaData->RightFaceBoundaryCondition,  //TopLeftBoundary, TopRightBoundary,
            &grid::MHD_CIDWorker) == FAIL)
      ENZO_FAIL("MHD_CID: CheckForOverlap failed.");
    OldFineLevelIterator = OldFineLevelIterator->NextGridThisLevel;
  }

  return SUCCESS;
}
