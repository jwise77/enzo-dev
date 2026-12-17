/***********************************************************************
/
/  GRID CLASS (CORRECT SOLUTION GIVEN ORIGINAL AND REFINED FLUXES)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Robert Harkness
/  date:       January, 2003
/	       Include extra fields beyond Metallicity!
/  modified2:  David Collins & Rick Wagner
/  date:       May, 2005
/	       Include flux correction for outside grids.
/              Re-instated CorrectBoundaryFlux code.
/  modified2: David Collins, 2005
/              Updated algebra so Cosmological Expansion is also
/              conservative.  This fix also came with fixes to euler.src and
/              Grid_GetProjectedBoundaryFluxes.C, so make sure you get those.
/
/  PURPOSE:    Ensures conservation of stuff.
/
/  RETURNS: SUCCESS or FAIL 
/
************************************************************************/

// Given both the original and refined fluxes for a subgrid in the current
//   grid, correct the solution in the cells just outside the solution to
//   reflect the new fluxes (which are determined from the solution of
//   the subgrid).
//   Note that if the subgrid is on the boundary of the current grid, we
//     do not correct the values but instead replace the boundary fluxes
//     for the current time step (BoundaryFluxesThisTimeStep).
//   Also note that subgrids sharing a face with This Grid, but not proper subgrids,
//   also need to be taken into account.

#include <stdio.h>
#include <cstring>
#include <cstdint>
#include <vector>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoDevicePool.h"
#include "EnzoEOSPrimitives.h"
#include "EnzoExec.h"
#include "EnzoGpuBatch.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"

/* function prototypes */

Eint FindField(Eint f, Eint farray[], Eint n);
Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
Eint MakeFieldConservative(field_type field);

namespace {

ENZO_BEGIN_DECLARE_TARGET

struct FluxCorrectMeta {
  Eint nfields = 0;
  Eint nlist = 0;
  Eint list[MAX_NUMBER_OF_BARYON_FIELDS];
  Eint is_color_density[MAX_NUMBER_OF_BARYON_FIELDS];
  Eint is_pos_check[MAX_NUMBER_OF_BARYON_FIELDS];
  Eint is_cons_scale[MAX_NUMBER_OF_BARYON_FIELDS];
  Eint is_species_scale[MAX_NUMBER_OF_BARYON_FIELDS];
};

struct UfgBfTask {
  Real *d_bf;
  const Real *d_child_flux;
  std::size_t bf_dim_off;
  std::size_t bf_face;
  std::size_t src_dim_off;
  std::size_t src_face;
  Eint bf_nf;
  Eint src_nf;
  Eint d0;
  Eint d1;
  Eint rx;
  Eint ry;
  Eint rz;
  Eint nx;
  Eint ny;
  Eint nz;
  Eint s0;
  Eint s1;
  Eint s2;
  Eint gfs0;
  Eint gfs1;
  Eint gfs2;
  Eint gfd0;
  Eint gfd1;
  Eint side;
  Real dArea;
};

struct UfgCellTask {
  Real *d_slab;
  const Real *d_init;
  const Real *d_child_flux;
  std::size_t fstride;
  std::size_t init_dim_off;
  std::size_t init_face;
  std::size_t src_dim_off;
  std::size_t src_face;
  Eint init_nf;
  Eint src_nf;
  Eint gd0;
  Eint gd1;
  Eint s0;
  Eint s1;
  Eint s2;
  Eint cell_offset;
  Eint nx;
  Eint ny;
  Eint nz;
  Eint dim0;
  Eint dim1;
  Eint ioff0;
  Eint ioff1;
  Eint ioff2;
  Eint roff0;
  Eint roff1;
  Eint roff2;
  Eint d0;
  Eint d1;
  Eint rx;
  Eint ry;
  Eint rz;
  Eint side;
  Eint is_subling;
  Real dArea;
};

inline Eint ufg_find_task(const std::size_t *offs, Eint lo_init, Eint hi_init,
                          std::size_t pos) noexcept {
  Eint lo = lo_init;
  Eint hi = hi_init;
  while (lo < hi) {
    const Eint mid = lo + (hi - lo + 1) / 2;
    if (offs[mid] <= pos) {
      lo = mid;
    } else {
      hi = mid - 1;
    }
  }
  return lo;
}

inline Real ufg_project_flux(const Real *d_src, std::size_t src_dim_off, std::size_t src_face,
                             Eint src_nf, Eint side, Eint fld, Eint pi, Eint pj, Eint pk, Eint d0,
                             Eint d1, Eint rx, Eint ry, Eint rz, Real dArea) noexcept {
  const std::size_t sbase =
      src_dim_off + static_cast<std::size_t>(side * src_nf + fld) * src_face;
  Real sum = Real(0.0);
  for (Eint ok = 0; ok < rz; ++ok) {
    const Eint sk = pk * rz + ok;
    for (Eint oj = 0; oj < ry; ++oj) {
      const Eint sj = pj * ry + oj;
      const std::size_t row = static_cast<std::size_t>(sk * d1 + sj) * static_cast<std::size_t>(d0);
      for (Eint oi = 0; oi < rx; ++oi) {
        sum += d_src[sbase + row + static_cast<std::size_t>(pi * rx + oi)];
      }
    }
  }
  return sum * dArea;
}

ENZO_END_DECLARE_TARGET

}  // namespace

Eint grid::CorrectForRefinedFluxes(fluxes *InitialFluxes, fluxes *RefinedFluxes,
                                   fluxes *BoundaryFluxesThisTimeStep, Eint SUBlingGrid,
                                   TopGridData *MetaData) {
  // Return if this doesn't concern us.

  if (ProcessorNumber != MyProcessorNumber || !UseHydro)
    return SUCCESS;

  // declarations

  Eint i1, i2, i, j, k, dim, field, ffield, index;
  Eint FieldIndex, FluxIndex, GridFluxIndex, Offset, RefinedFluxIndex;
  Eint End[MAX_DIMENSION], Start[MAX_DIMENSION];

  //Dimensions of Initial and Refined fluxes.  ("Dim" should be "InitialDim")
  Eint Dim[MAX_DIMENSION], RefinedDim[MAX_DIMENSION] = {0, 0, 0};

  //Dimension and Start Index for the ParentGrid (this grid) boundary flux.
  Eint GridFluxDim[MAX_DIMENSION], GridFluxStartIndex[MAX_DIMENSION];

  // Used for calculating position in the RefinedFlux and InitialFlux data structure.
  Eint RefinedOffset[MAX_DIMENSION] = {0, 0, 0}, InitialOffset[MAX_DIMENSION] = {0, 0, 0};

  //Internal flags: Correct the BaryonField
  Eint CorrectLeftBaryonField, CorrectRightBaryonField;
  //For correction of the Parent Grid (this grid) boundary flux.
  Eint CorrectLeftBoundaryFlux, CorrectRightBoundaryFlux;
  Real CorrectionAmountLeft = 0.0, CorrectionAmountRight = 0.0;
  //Floor for colour fields, the same as min_color in euler.F
  const Real min_color = 1e-5 * tiny_number;

  std::int64_t GlobalDim;

  /* If there are no fields, don't do anything. */

  if (NumberOfBaryonFields > 0) {
    const bool use_gpu_flux = (enzo::target::gpu_active() && Coordinate == Cartesian);
    if (use_gpu_flux) {
      this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      RequireFluxesOnDevice(InitialFluxes, GridRank, NumberOfBaryonFields,
                            enzo::target::AccessMode::kReadOnly);
      RequireFluxesOnDevice(RefinedFluxes, GridRank, NumberOfBaryonFields,
                            enzo::target::AccessMode::kReadOnly);
      if (BoundaryFluxesThisTimeStep != NULL) {
        RequireFluxesOnDevice(BoundaryFluxesThisTimeStep, GridRank, NumberOfBaryonFields,
                              enzo::target::AccessMode::kReadWrite);
      }
    } else {
      if (enzo::target::gpu_active()) {
        this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      }
      RequireFluxesOnHost(InitialFluxes, enzo::target::AccessMode::kReadOnly);
      RequireFluxesOnHost(RefinedFluxes, enzo::target::AccessMode::kReadOnly);
      if (BoundaryFluxesThisTimeStep != NULL) {
        RequireFluxesOnHost(BoundaryFluxesThisTimeStep, enzo::target::AccessMode::kReadWrite);
      }
    }
    /* Find fields: density, total energy, velocity1-3. */

    Eint DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num, B3Num;
    if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                         B2Num, B3Num) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifyPhysicalQuantities.");
    }

    //dcc kludge:  Just remove a(t)? 09/06/05
    /* If using comoving coordinates, compute a(t) because we'll need it
       to multiply against the CellWidth. */

    //  DC revision September 16th 2005
    //    FLOAT a = 1, dadt;
    //    if (ComovingCoordinates)
    //      if (CosmologyComputeExpansionFactor(Time, &a, &dadt) == FAIL) {
    //        ENZO_FAIL("Error in CosmologyComputeExpansionFactors.\n");
    //      }

    /* Main loop over all faces. */

    for (dim = 0; dim < GridRank; dim++) {
      if (GridDimension[dim] > 1) {
        /* Check that the dims of InitialFluxes & RefinedFluxes are the same */

        /* don't do this for SUBlings */
        if (SUBlingGrid == FALSE) {
          for (j = 0; j < GridRank; j++)
            if ((InitialFluxes->LeftFluxStartGlobalIndex[dim][j] !=
                 RefinedFluxes->LeftFluxStartGlobalIndex[dim][j]) ||
                (InitialFluxes->LeftFluxEndGlobalIndex[dim][j] !=
                 RefinedFluxes->LeftFluxEndGlobalIndex[dim][j])) {
              //	      printf("dim=%" ISYM " / j=%" ISYM " //// %" ISYM " == %" ISYM " :: %" ISYM " == %" ISYM "\n",
              //		     dim, j,
              //		     InitialFluxes->LeftFluxStartGlobalIndex[dim][j],
              //		     RefinedFluxes->LeftFluxStartGlobalIndex[dim][j],
              //		     InitialFluxes->LeftFluxEndGlobalIndex[dim][j],
              //		     RefinedFluxes->LeftFluxEndGlobalIndex[dim][j]);
              ENZO_FAIL("InitialFluxes & RefinedFluxes are different.\n");
            }
          /* Error check Fluxes to make sure they all exist. */
          for (field = 0; field < NumberOfBaryonFields; field++)
            if ((InitialFluxes->LeftFluxes[field][dim] == NULL) ||
                (RefinedFluxes->LeftFluxes[field][dim] == NULL) ||
                (InitialFluxes->RightFluxes[field][dim] == NULL) ||
                (RefinedFluxes->RightFluxes[field][dim] == NULL)) {
              enzo::print(stderr, "Some Flux data is not present.\n");
              return FAIL;
            }
        }

        //by default, we want to correct the flux.
        CorrectLeftBaryonField = CorrectRightBaryonField = TRUE;
        if (SUBlingGrid == TRUE) {
          /* calculate Global dimensions on this level */
          GlobalDim = enzo::nint<std::int64_t>((DomainRightEdge[dim] - DomainLeftEdge[dim]) /
                                               CellWidth[dim][0]);

          /* get the dims of the refined fluxes to calculate
	     array indices */

          for (i = 0; i < MAX_DIMENSION; i++) {
            RefinedDim[i] = RefinedFluxes->LeftFluxEndGlobalIndex[dim][i] -
                            RefinedFluxes->LeftFluxStartGlobalIndex[dim][i] + 1;
          }

          /* check if SUBling left or right edge lies on
	     Domain boundary, and if so, modulo the indices,
	     otherwise, bump the indices to match the initial flux's.
	  */

          if (RefinedFluxes->LeftFluxStartGlobalIndex[dim][dim] == 0 &&
              MetaData->LeftFaceBoundaryCondition[dim] == periodic) {
            RefinedFluxes->LeftFluxStartGlobalIndex[dim][dim] = GlobalDim - 1;
            RefinedFluxes->LeftFluxEndGlobalIndex[dim][dim] = GlobalDim - 1;
          } else {
            RefinedFluxes->LeftFluxStartGlobalIndex[dim][dim]--;
            RefinedFluxes->LeftFluxEndGlobalIndex[dim][dim]--;
          }

          if (RefinedFluxes->RightFluxStartGlobalIndex[dim][dim] == GlobalDim - 1 &&
              MetaData->RightFaceBoundaryCondition[dim] == periodic) {
            RefinedFluxes->RightFluxStartGlobalIndex[dim][dim] = 0;
            RefinedFluxes->RightFluxEndGlobalIndex[dim][dim] = 0;
          } else {
            RefinedFluxes->RightFluxStartGlobalIndex[dim][dim]++;
            RefinedFluxes->RightFluxEndGlobalIndex[dim][dim]++;
          }

          /* check to see if we're doing this dimension at all.
	     only the dimension of contact needs to be checked,
	     since SUBling grids can only have contact along a
	     single axis. any corrections to this statement
	     earns a beer */

          //note these are integers, so comparing them directly is ok.
          //Also note that here we don't do the complete check for SUBling-ness.
          //More logic is necessary for any two arbitrary grids, but it's been done
          //already in populating the SUBling list.  Here, all we need
          //to do is determine which face needs the correction, as we already know one exists.

          if (InitialFluxes->RightFluxStartGlobalIndex[dim][dim] ==
              RefinedFluxes->LeftFluxStartGlobalIndex[dim][dim]) {
            CorrectRightBaryonField = TRUE;
          } else {
            CorrectRightBaryonField = FALSE;
          }

          if (InitialFluxes->LeftFluxStartGlobalIndex[dim][dim] ==
              RefinedFluxes->RightFluxStartGlobalIndex[dim][dim]) {
            CorrectLeftBaryonField = TRUE;
          } else {
            CorrectLeftBaryonField = FALSE;
          }

          for (i = 0; i < MAX_DIMENSION; i++) {
            /* calculate the offset, so the index of the refined fluxes can
	       be determined from the grid's index */
            RefinedOffset[i] = enzo::max(InitialFluxes->LeftFluxStartGlobalIndex[dim][i] -
                                             RefinedFluxes->LeftFluxStartGlobalIndex[dim][i],
                                         0);
          }

          RefinedFluxes->LeftFluxStartGlobalIndex[dim][dim] = 0;
          RefinedOffset[dim] = 0;

        }  //Subling == TRUE

        if (CorrectLeftBaryonField || CorrectRightBaryonField) {
          /* Compute Start and end indicies of flux region (with respect to
	     the current grid's flux region). */

          for (i = 0; i < MAX_DIMENSION; i++) {
            Start[i] = 0;
            End[i] = 0;
          }

          /* start index = subgrid flux left edge global index -
	     grid far left edge global index
	     end index = subgrid flux right edge -
	     grid far left edge global index. */

          /* modified to account for different dimensions to the
	     initial and refined fluxes */

          for (i = 0; i < GridRank; i++) {
            Start[i] = enzo::max(InitialFluxes->LeftFluxStartGlobalIndex[dim][i],
                                 RefinedFluxes->LeftFluxStartGlobalIndex[dim][i]) -
                       enzo::nint<std::int64_t>((CellLeftEdge[i][0] - DomainLeftEdge[i]) /
                                                CellWidth[i][0]);
            End[i] = enzo::min(InitialFluxes->LeftFluxEndGlobalIndex[dim][i],
                               RefinedFluxes->LeftFluxEndGlobalIndex[dim][i]) -
                     enzo::nint<std::int64_t>((CellLeftEdge[i][0] - DomainLeftEdge[i]) /
                                              CellWidth[i][0]);

            if (Start[i] < 0 || End[i] > GridDimension[i]) {
              enzo::print(stderr, "Start/End[{}] = {}/{}\n", dim, Start[i], End[i]);
              enzo::print(stderr, "{} {} {}\n", enzo::full_prec(CellLeftEdge[i][0]),
                          enzo::full_prec(CellWidth[i][0]),
                          InitialFluxes->LeftFluxStartGlobalIndex[dim][i]);
              ENZO_FAIL("Error in FluxFix_Grid_CorrectForRefinedFluxes!\n");
            }
          }

          /* Correct vector to point at cells just outside the left face.
	     Start[dim] and End[dim] should be the same because the
	     layer to be corrected is but one cell thick. */

          Start[dim] = enzo::max(Start[dim] - 1, 0);
          End[dim] = Start[dim];

          /* Compute Dimensions of InitialFluxes */

          for (i = 0; i < MAX_DIMENSION; i++)
            Dim[i] = End[i] - Start[i] + 1;

          /* Compute Offset (in baryon field) for right side of face.
	     The +2 is there because we want to correct the cells just the
	     right face.*/

          Offset = InitialFluxes->RightFluxStartGlobalIndex[dim][dim] -
                   InitialFluxes->LeftFluxStartGlobalIndex[dim][dim] + 2;
          Offset = enzo::min(Offset, GridDimension[dim] - 1);  // this isn't needed (?)

          //For SUBling grids, alter Offset, Start, and End to reflect that we're
          //adjusting the INNER edge of the grid if the SUBgrid is outside of it.

          if (SUBlingGrid) {
            Offset -= 2;
            Start[dim]++;
            End[dim]++;

            //Also correct Dim, the size of the Initial Flux: it comes from This Grid,
            //not the Subgrid.

            for (i = 0; i < GridRank; i++)
              if (i != dim) {
                Dim[i] = GridEndIndex[i] - GridStartIndex[i] + 1;
                InitialOffset[i] = enzo::max(RefinedFluxes->LeftFluxStartGlobalIndex[dim][i] -
                                                 InitialFluxes->LeftFluxStartGlobalIndex[dim][i],
                                             0);
              } else {
                Dim[i] = 1;
                InitialOffset[i] = 0;
              }
          }

          /* Check to see if we should correct BoundaryFluxesThisTimeStep
	     instead of the fields themselves. */

          CorrectLeftBoundaryFlux = FALSE;
          CorrectRightBoundaryFlux = FALSE;

          if (Start[dim] == GridStartIndex[dim] - 1) {
            CorrectLeftBoundaryFlux = TRUE;
            CorrectLeftBaryonField = FALSE;
          }
          if (Start[dim] + Offset == GridEndIndex[dim] + 1) {
            CorrectRightBoundaryFlux = TRUE;
            CorrectRightBaryonField = FALSE;
          }

          /* Set GridFluxStartIndex to the starting position of the flux
	     plane (i.e. exclude grid boundary zones), except for the direction
	     of the flux is set such that GridStartIndex[dim] - Start[dim] = 0 */

          for (i = 0; i < MAX_DIMENSION; i++) {
            GridFluxStartIndex[i] = GridStartIndex[i];
            GridFluxDim[i] = GridEndIndex[i] - GridStartIndex[i] + 1;
          }

          GridFluxStartIndex[dim] = Start[dim];
          GridFluxDim[dim] = 1;

          /* Turn Offset (in dim direction) to Offset (in field array) */

          for (i = 0; i < dim; i++)
            Offset *= GridDimension[i];

          // Create an ordered list to store the fields in the order we wish to
          // process them.
          std::vector<Eint> fieldNumberList;

          // Add density, total energy, then internal energy to the field list
          // first.  If we do not process those fields first, then the result
          // could become dependent on the order of the fields in BaryonField
          // if any of the three initial fields are less than or equal to zero.
          // NB: If a field does not exist, e.g. InternalEnergy, then the XXNum
          // value is equal to 0, which is the same value for the field at
          // BaryonField[0].  Therefore, we cannot use a >= 0 condition to check
          // if the field exists.  Instead, we check that FieldType[XXNum] is the
          // expected field type.
          if (FieldType[DensNum] == Density) {
            fieldNumberList.push_back(DensNum);
          }
          if (RadiativeCooling == 0) {
            if (FieldType[TENum] == TotalEnergy) {
              fieldNumberList.push_back(TENum);
            }
            if (FieldType[GENum] == InternalEnergy) {
              fieldNumberList.push_back(GENum);
            }
          }
          // When FluxCorrection is set to 2, species will be directly corrected
          // like density, total energy, and internal energy
          if (FluxCorrection == 2) {
            for (field = 0; field < NumberOfBaryonFields; field++) {
              if (FieldType[field] >= ElectronDensity && FieldType[field] <= ExtraType1) {
                fieldNumberList.push_back(field);
              }
            }
          }

          if (use_gpu_flux) {
            for (field = 0; field < NumberOfBaryonFields; field++) {
              if (FieldTypeNoInterpolate(FieldType[field]) == FALSE &&
                  FieldType[field] != Density && FieldType[field] != TotalEnergy &&
                  FieldType[field] != InternalEnergy && FieldType[field] < ElectronDensity &&
                  FieldType[field] != DrivingField1 && FieldType[field] != DrivingField2 &&
                  FieldType[field] != DrivingField3 && FieldType[field] != GravPotential &&
                  FieldType[field] != DebugField) {
                fieldNumberList.push_back(field);
              }
            }

            FluxCorrectMeta h_meta{};
            h_meta.nfields = NumberOfBaryonFields;
            h_meta.nlist = static_cast<Eint>(fieldNumberList.size());
            for (Eint fi = 0; fi < h_meta.nlist; ++fi) {
              const Eint fld = fieldNumberList[static_cast<std::size_t>(fi)];
              h_meta.list[fi] = fld;
              h_meta.is_color_density[fi] =
                  (FieldTypeIsDensity(FieldType[fld]) == TRUE && FieldType[fld] != Density) ? 1 : 0;
              h_meta.is_pos_check[fi] =
                  (FieldType[fld] == Density || FieldType[fld] == TotalEnergy ||
                   FieldType[fld] == InternalEnergy)
                      ? 1
                      : 0;
            }
            for (Eint f = 0; f < NumberOfBaryonFields; ++f) {
              h_meta.is_cons_scale[f] =
                  (HydroMethod != Zeus_Hydro &&
                   (RadiativeCooling == 0 ||
                    (FieldType[f] != TotalEnergy && FieldType[f] != InternalEnergy)) &&
                   MakeFieldConservative(FieldType[f]))
                      ? 1
                      : 0;
              h_meta.is_species_scale[f] =
                  (FluxCorrection == 1 &&
                   ((FieldType[f] >= ElectronDensity && FieldType[f] <= ExtraType1) ||
                    FieldType[f] == MetalSNIaDensity || FieldType[f] == MetalSNIIDensity) &&
                   FieldTypeNoInterpolate(FieldType[f]) == FALSE &&
                   FieldTypeIsRadiation(FieldType[f]) == FALSE)
                      ? 1
                      : 0;
            }

            const Eint nx = End[0] - Start[0] + 1;
            const Eint ny = End[1] - Start[1] + 1;
            const Eint nz = End[2] - Start[2] + 1;
            const Eint nface = nx * ny * nz;
            const Eint nplane = nx * ny;

            FluxCorrectMeta *d_meta = nullptr;
            if (enzo::target::unified_memory_compiled()) {
              d_meta = &h_meta;
            } else {
              d_meta = static_cast<FluxCorrectMeta *>(
                  enzo::device_pool::alloc_device_slab(sizeof(FluxCorrectMeta)));
              enzo::device_pool::memcpy_h2d(d_meta, &h_meta, sizeof(FluxCorrectMeta), 0,
                                            enzo::target::FieldGroupIndex::kCount);
            }

            const Real *d_init = InitialFluxes->FluxDeviceSlab;
            const Real *d_ref = RefinedFluxes->FluxDeviceSlab;
            const std::size_t init_dim_off = InitialFluxes->FluxDimOffset[dim];
            const std::size_t init_face =
                static_cast<std::size_t>(InitialFluxes->FluxFaceSize[dim]);
            const Eint init_nf = InitialFluxes->FluxNumFields;
            const std::size_t ref_dim_off = RefinedFluxes->FluxDimOffset[dim];
            const std::size_t ref_face = static_cast<std::size_t>(RefinedFluxes->FluxFaceSize[dim]);
            const Eint ref_nf = RefinedFluxes->FluxNumFields;

            const Eint dim0 = Dim[0];
            const Eint dim1 = Dim[1];
            const Eint rdim0 = RefinedDim[0];
            const Eint rdim1 = RefinedDim[1];
            const Eint ioff0 = InitialOffset[0];
            const Eint ioff1 = InitialOffset[1];
            const Eint ioff2 = InitialOffset[2];
            const Eint roff0 = RefinedOffset[0];
            const Eint roff1 = RefinedOffset[1];
            const Eint roff2 = RefinedOffset[2];
            const bool is_subling = (SUBlingGrid != FALSE);

            enzo::exec::ExecPolicy pol;
            pol.allow_gpu = true;

            /* Update device BoundaryFluxesThisTimeStep directly when touching parent boundary. */
            if ((CorrectLeftBoundaryFlux || CorrectRightBoundaryFlux) &&
                CorrectParentBoundaryFlux && BoundaryFluxesThisTimeStep != NULL &&
                BoundaryFluxesThisTimeStep->FluxDeviceSlab != nullptr && d_ref != nullptr &&
                h_meta.nlist > 0 && nface > 0) {
              Real *d_bf = BoundaryFluxesThisTimeStep->FluxDeviceSlab;
              const std::size_t bf_dim_off = BoundaryFluxesThisTimeStep->FluxDimOffset[dim];
              const std::size_t bf_face =
                  static_cast<std::size_t>(BoundaryFluxesThisTimeStep->FluxFaceSize[dim]);
              const Eint bf_nf = BoundaryFluxesThisTimeStep->FluxNumFields;
              const Eint s0 = Start[0];
              const Eint s1 = Start[1];
              const Eint s2 = Start[2];
              const Eint gfs0 = GridFluxStartIndex[0];
              const Eint gfs1 = GridFluxStartIndex[1];
              const Eint gfs2 = GridFluxStartIndex[2];
              const Eint gfd0 = GridFluxDim[0];
              const Eint gfd1 = GridFluxDim[1];
              const bool do_lbf = (CorrectLeftBoundaryFlux != 0);
              const bool do_rbf = (CorrectRightBoundaryFlux != 0);
              const Eint nlist = h_meta.nlist;
              const Eint nbf_work = nlist * nface;
              enzo::exec::parallel_for_1d(nbf_work, pol, [=](Eint tid) {
                const Eint fi = tid / nface;
                const Eint fpos = tid - fi * nface;
                const Eint kk = fpos / nplane;
                const Eint rem = fpos - kk * nplane;
                const Eint jj = rem / nx;
                const Eint ii = rem - jj * nx;
                const Eint fld = d_meta->list[fi];
                const std::size_t fidx = static_cast<std::size_t>(
                    ((kk + ioff2) * dim1 + (jj + ioff1)) * dim0 + (ii + ioff0));
                const std::size_t gfidx = static_cast<std::size_t>(
                    (s0 + ii - gfs0) + (s1 + jj - gfs1) * gfd0 + (s2 + kk - gfs2) * gfd1 * gfd0);
                if (do_lbf) {
                  d_bf[bf_dim_off + static_cast<std::size_t>(fld) * bf_face + gfidx] =
                      d_ref[ref_dim_off + static_cast<std::size_t>(fld) * ref_face + fidx];
                }
                if (do_rbf) {
                  d_bf[bf_dim_off + static_cast<std::size_t>(bf_nf + fld) * bf_face + gfidx] =
                      d_ref[ref_dim_off + static_cast<std::size_t>(ref_nf + fld) * ref_face + fidx];
                }
              });
            }

            if ((CorrectLeftBaryonField || CorrectRightBaryonField) && d_init != nullptr &&
                d_ref != nullptr && nface > 0) {
              Real *d_slab = this->GetDeviceBaryonSlab();
              const Eint fstride = this->GetBaryonFieldStride();
              const Eint gd0 = GridDimension[0];
              const Eint gd1 = GridDimension[1];
              const Eint s0 = Start[0];
              const Eint s1 = Start[1];
              const Eint s2 = Start[2];
              const Eint off = Offset;
              const bool do_left = (CorrectLeftBaryonField != 0);
              const bool do_right = (CorrectRightBaryonField != 0);
              const bool dual_e = (DualEnergyFormalism == TRUE);
              const bool use_mhd = (UseMHD != 0);
              const Eint rank = GridRank;
              const Eint dens_f = DensNum;
              const Eint ge_f = GENum;
              const Eint te_f = TENum;
              const Eint v1_f = Vel1Num;
              const Eint v2_f = Vel2Num;
              const Eint v3_f = Vel3Num;
              const Eint b1_f = B1Num;
              const Eint b2_f = B2Num;
              const Eint b3_f = B3Num;
              const Real tiny_v = static_cast<Real>(tiny_number);
              const Real min_col = min_color;

              enzo::exec::parallel_for_1d(nface, pol, [=](Eint fpos) {
                const Eint kk = fpos / nplane;
                const Eint rem = fpos - kk * nplane;
                const Eint jj = rem / nx;
                const Eint ii = rem - jj * nx;
                const std::size_t idx_l =
                    (static_cast<std::size_t>(s2 + kk) * static_cast<std::size_t>(gd1) +
                     static_cast<std::size_t>(s1 + jj)) *
                        static_cast<std::size_t>(gd0) +
                    static_cast<std::size_t>(s0 + ii);
                const std::size_t idx_r = idx_l + static_cast<std::size_t>(off);

                const std::size_t fidx = static_cast<std::size_t>(
                    ((kk + ioff2) * dim1 + (jj + ioff1)) * dim0 + (ii + ioff0));
                const std::size_t rfidx =
                    is_subling ? static_cast<std::size_t>(
                                     ((kk + roff2) * rdim1 + (jj + roff1)) * rdim0 + (ii + roff0))
                               : fidx;

                const Eint nf_tot = d_meta->nfields;
                const Eint nlist = d_meta->nlist;
                const Real rho_l0 = d_slab[static_cast<std::size_t>(dens_f) * fstride + idx_l];
                const Real rho_r0 = d_slab[static_cast<std::size_t>(dens_f) * fstride + idx_r];

                for (Eint f = 0; f < nf_tot; ++f) {
                  Real *fp = d_slab + static_cast<std::size_t>(f) * fstride;
                  if (d_meta->is_cons_scale[f]) {
                    fp[idx_l] *= rho_l0;
                    fp[idx_r] *= rho_r0;
                  }
                  if (d_meta->is_species_scale[f]) {
                    fp[idx_l] /= rho_l0;
                    fp[idx_r] /= rho_r0;
                  }
                }

                bool undo_left = false;
                bool undo_right = false;
                for (Eint fi = 0; fi < nlist; ++fi) {
                  const Eint fld = d_meta->list[fi];
                  Real *fp = d_slab + static_cast<std::size_t>(fld) * fstride;
                  const Real init_l =
                      d_init[init_dim_off + static_cast<std::size_t>(fld) * init_face + fidx];
                  const Real init_r =
                      d_init[init_dim_off + static_cast<std::size_t>(init_nf + fld) * init_face +
                             fidx];
                  const Real ref_l =
                      d_ref[ref_dim_off + static_cast<std::size_t>(fld) * ref_face + rfidx];
                  const Real ref_r =
                      d_ref[ref_dim_off + static_cast<std::size_t>(ref_nf + fld) * ref_face +
                            rfidx];
                  const Real dl = !is_subling ? (init_l - ref_l) : -(init_l - ref_r);
                  const Real dr = !is_subling ? -(init_r - ref_r) : (init_r - ref_l);

                  if (do_left && !undo_left) {
                    fp[idx_l] += dl;
                    if (d_meta->is_color_density[fi] && fp[idx_l] <= Real(0.0)) {
                      fp[idx_l] = min_col;
                    } else if (d_meta->is_pos_check[fi] && fp[idx_l] <= Real(0.0)) {
                      for (Eint u = 0; u <= fi; ++u) {
                        const Eint ufld = d_meta->list[u];
                        const Real u_il = d_init[init_dim_off +
                                                 static_cast<std::size_t>(ufld) * init_face + fidx];
                        const Real u_rl =
                            d_ref[ref_dim_off + static_cast<std::size_t>(ufld) * ref_face + rfidx];
                        const Real u_rr =
                            d_ref[ref_dim_off + static_cast<std::size_t>(ref_nf + ufld) * ref_face +
                                  rfidx];
                        const Real u_dl = !is_subling ? (u_il - u_rl) : -(u_il - u_rr);
                        d_slab[static_cast<std::size_t>(ufld) * fstride + idx_l] -= u_dl;
                      }
                      undo_left = true;
                    }
                  }
                  if (do_right && !undo_right) {
                    fp[idx_r] += dr;
                    if (d_meta->is_color_density[fi] && fp[idx_r] <= Real(0.0)) {
                      fp[idx_r] = min_col;
                    } else if (d_meta->is_pos_check[fi] && fp[idx_r] <= Real(0.0)) {
                      for (Eint u = 0; u <= fi; ++u) {
                        const Eint ufld = d_meta->list[u];
                        const Real u_ir =
                            d_init[init_dim_off +
                                   static_cast<std::size_t>(init_nf + ufld) * init_face + fidx];
                        const Real u_rl =
                            d_ref[ref_dim_off + static_cast<std::size_t>(ufld) * ref_face + rfidx];
                        const Real u_rr =
                            d_ref[ref_dim_off + static_cast<std::size_t>(ref_nf + ufld) * ref_face +
                                  rfidx];
                        const Real u_dr = !is_subling ? -(u_ir - u_rr) : (u_ir - u_rl);
                        d_slab[static_cast<std::size_t>(ufld) * fstride + idx_r] -= u_dr;
                      }
                      undo_right = true;
                    }
                  }
                }

                const Real rho_l1 = d_slab[static_cast<std::size_t>(dens_f) * fstride + idx_l];
                const Real rho_r1 = d_slab[static_cast<std::size_t>(dens_f) * fstride + idx_r];

                for (Eint f = 0; f < nf_tot; ++f) {
                  Real *fp = d_slab + static_cast<std::size_t>(f) * fstride;
                  if (d_meta->is_cons_scale[f]) {
                    fp[idx_l] /= rho_l1;
                    fp[idx_r] /= rho_r1;
                  }
                }

                if (dual_e) {
                  for (Eint side = 0; side < 2; ++side) {
                    const std::size_t cidx = (side == 0) ? idx_l : idx_r;
                    const Real rho_c = (side == 0) ? rho_l1 : rho_r1;
                    Real ge = d_slab[static_cast<std::size_t>(ge_f) * fstride + cidx];
                    if (ge < tiny_v) {
                      ge = tiny_v;
                      d_slab[static_cast<std::size_t>(ge_f) * fstride + cidx] = ge;
                    }
                    const Real vx = d_slab[static_cast<std::size_t>(v1_f) * fstride + cidx];
                    const Real vy = (rank > 1)
                                        ? d_slab[static_cast<std::size_t>(v2_f) * fstride + cidx]
                                        : Real(0.0);
                    const Real vz = (rank > 2)
                                        ? d_slab[static_cast<std::size_t>(v3_f) * fstride + cidx]
                                        : Real(0.0);
                    const Real bx = use_mhd
                                        ? d_slab[static_cast<std::size_t>(b1_f) * fstride + cidx]
                                        : Real(0.0);
                    const Real by = use_mhd
                                        ? d_slab[static_cast<std::size_t>(b2_f) * fstride + cidx]
                                        : Real(0.0);
                    const Real bz = use_mhd
                                        ? d_slab[static_cast<std::size_t>(b3_f) * fstride + cidx]
                                        : Real(0.0);
                    d_slab[static_cast<std::size_t>(te_f) * fstride + cidx] =
                        enzo::eos::restore_total_energy(ge, rho_c, vx, vy, vz, bx, by, bz, rank,
                                                        use_mhd);
                  }
                }

                for (Eint f = 0; f < nf_tot; ++f) {
                  if (d_meta->is_species_scale[f]) {
                    Real *fp = d_slab + static_cast<std::size_t>(f) * fstride;
                    fp[idx_l] *= rho_l1;
                    fp[idx_r] *= rho_r1;
                  }
                }
              });
            }

            if (!enzo::target::unified_memory_compiled()) {
              enzo::device_pool::free_device_slab(d_meta, sizeof(FluxCorrectMeta));
            }
          } else {
            for (field = 0; field < NumberOfBaryonFields; field++) {
              // Multiply faces by density to get conserved quantities
              // (only multiply fields which we are going to correct)
              if (HydroMethod != Zeus_Hydro &&
                  (RadiativeCooling == 0 ||
                   (FieldType[field] != TotalEnergy && FieldType[field] != InternalEnergy)) &&
                  MakeFieldConservative(FieldType[field])) {
                for (k = Start[2]; k <= End[2]; k++) {
                  for (j = Start[1]; j <= End[1]; j++) {
                    index = (k * GridDimension[1] + j) * GridDimension[0] + Start[0];
                    for (i = Start[0]; i <= End[0]; i++, index++) {
                      BaryonField[field][index] *= BaryonField[DensNum][index];
                      BaryonField[field][index + Offset] *= BaryonField[DensNum][index + Offset];
                    }
                  }
                }
              }

              // Divide species by densities so that at the end we can multiply
              // them by the new density (species are not otherwise modified --
              // see the next comment).  This ensures that the species are changed
              // to keep the same fractional density.
              if (FluxCorrection == 1) {  // Skip this routine when FluxCorrection = 2
                if (((FieldType[field] >= ElectronDensity && FieldType[field] <= ExtraType1) ||
                     FieldType[field] == MetalSNIaDensity ||
                     FieldType[field] == MetalSNIIDensity) &&
                    FieldTypeNoInterpolate(FieldType[field]) == FALSE &&
                    FieldTypeIsRadiation(FieldType[field]) == FALSE) {
                  for (k = Start[2]; k <= End[2]; k++) {
                    for (j = Start[1]; j <= End[1]; j++) {
                      index = (k * GridDimension[1] + j) * GridDimension[0] + Start[0];
                      for (i = Start[0]; i <= End[0]; i++, index++) {
                        BaryonField[field][index] /= BaryonField[DensNum][index];
                        BaryonField[field][index + Offset] /= BaryonField[DensNum][index + Offset];
                      }
                    }
                  }
                }
              }

              if (FieldTypeNoInterpolate(FieldType[field]) == FALSE
                  // Density, total energy, and internal energy were already
                  // added above.
                  && FieldType[field] != Density && FieldType[field] != TotalEnergy &&
                  FieldType[field] != InternalEnergy && FieldType[field] < ElectronDensity &&
                  FieldType[field] != DrivingField1 && FieldType[field] != DrivingField2 &&
                  FieldType[field] != DrivingField3 && FieldType[field] != GravPotential &&
                  FieldType[field] != DebugField) {
                fieldNumberList.push_back(field);
              }
            }

            /* Correct face for difference between refined and initial fluxes.
	     (Don't do this for energy if radiative cooling is on because it's
	     no longer conserved.  Similarly, don't do it for the species
	     because they are not individually conserved either -- in fact,
	     this could be done for the conserved quantities like charge,
	     total number density summed over ionization, etc.) */

            if (Coordinate == Cartesian) {
              for (size_t index = 0; index < fieldNumberList.size(); ++index) {
                field = fieldNumberList[index];
                for (k = Start[2]; k <= End[2]; k++) {
                  for (j = Start[1]; j <= End[1]; j++) {
                    for (i = Start[0]; i <= End[0]; i++) {
                      /* Compute indexes. */

                      FieldIndex = (k * GridDimension[1] + j) * GridDimension[0] + i;
                      FluxIndex = ((k - Start[2] + InitialOffset[2]) * Dim[1] +
                                   (j - Start[1] + InitialOffset[1])) *
                                      Dim[0] +
                                  (i - Start[0] + InitialOffset[0]);

                      if (SUBlingGrid) {
                        RefinedFluxIndex = ((k - Start[2] + RefinedOffset[2]) * RefinedDim[1] +
                                            (j - Start[1] + RefinedOffset[1])) *
                                               RefinedDim[0] +
                                           (i - Start[0] + RefinedOffset[0]);

                      } else {
                        RefinedFluxIndex = FluxIndex;
                      }

                      GridFluxIndex = (i - GridFluxStartIndex[0]) +
                                      (j - GridFluxStartIndex[1]) * GridFluxDim[0] +
                                      (k - GridFluxStartIndex[2]) * GridFluxDim[1] * GridFluxDim[0];

                      if (CorrectLeftBoundaryFlux && CorrectParentBoundaryFlux) {
                        // This is not included in the "undo" in the event that density,
                        // total energy, or internal energy gives a negative value
                        // because this code only runs when
                        //    CorrectLeftBoundaryFlux == true,
                        // while the correction to the BaryonField values and the "undo"
                        // code only runs when
                        //    CorrectLeftBaryonField == true,
                        // and the two booleans are always set to be opposite in value.

                        BoundaryFluxesThisTimeStep->LeftFluxes[field][dim][GridFluxIndex] =
                            RefinedFluxes->LeftFluxes[field][dim][FluxIndex];
                      }

                      if (CorrectLeftBaryonField) {
                        if (SUBlingGrid == FALSE) {
                          CorrectionAmountLeft = InitialFluxes->LeftFluxes[field][dim][FluxIndex] -
                                                 RefinedFluxes->LeftFluxes[field][dim][FluxIndex];
                          BaryonField[field][FieldIndex] += CorrectionAmountLeft;

                        } else { /* if( SUBlingGrid == False) */

                          CorrectionAmountLeft =
                              -(InitialFluxes->LeftFluxes[field][dim][FluxIndex] -
                                RefinedFluxes->RightFluxes[field][dim][RefinedFluxIndex]);
                          BaryonField[field][FieldIndex] += CorrectionAmountLeft;
                        }
                      }

                      if (CorrectRightBoundaryFlux && CorrectParentBoundaryFlux) {
                        // This is not included in the "undo" in the event that density,
                        // total energy, or internal energy gives a negative value
                        // because this code only runs when
                        //    CorrectRightBoundaryFlux == true,
                        // while the correction to the BaryonField values and the "undo"
                        // code only runs when
                        //    CorrectRightBaryonField == true,
                        // and the two booleans are always set to be opposite in value.

                        BoundaryFluxesThisTimeStep->RightFluxes[field][dim][GridFluxIndex] =
                            RefinedFluxes->RightFluxes[field][dim][FluxIndex];
                      }

                      /* update only if necessary */
                      if (CorrectRightBaryonField) {
                        if (SUBlingGrid == FALSE) {
                          CorrectionAmountRight =
                              -(InitialFluxes->RightFluxes[field][dim][FluxIndex] -
                                RefinedFluxes->RightFluxes[field][dim][FluxIndex]);

                          BaryonField[field][FieldIndex + Offset] += CorrectionAmountRight;

                        } else { /* if( SUBlingGrid == FALSE ) */
                          CorrectionAmountRight =
                              InitialFluxes->RightFluxes[field][dim][FluxIndex] -
                              RefinedFluxes->LeftFluxes[field][dim][RefinedFluxIndex];
                          BaryonField[field][FieldIndex + Offset] += CorrectionAmountRight;

                        }  // else /* if( SUBlingGrid == FALSE ) */
                      }  // if(CorrectRightBaryonField)

                      /* A colour left non-positive by its correction is floored on
		       its own. Undoing every field of the cell instead would also drop its gas, 
			   metal and momentum corrections. */

                      if (FieldTypeIsDensity(FieldType[field]) == TRUE &&
                          FieldType[field] != Density) {
                        if (CorrectLeftBaryonField && BaryonField[field][FieldIndex] <= 0)
                          BaryonField[field][FieldIndex] = min_color;
                        if (CorrectRightBaryonField && BaryonField[field][FieldIndex + Offset] <= 0)
                          BaryonField[field][FieldIndex + Offset] = min_color;
                      }

                      else if (FieldType[field] == Density || FieldType[field] == TotalEnergy ||
                               FieldType[field] == InternalEnergy) {
                        /* If new density & energy is < 0 then undo the
			 flux correction. */

                        if (CorrectLeftBaryonField && BaryonField[field][FieldIndex] <= 0) {
                          if (SUBlingGrid == FALSE) {
                            if (debug)
                              enzo::print(
                                  "P({}) -- CFRFl warn: {:e} {:e} {:e} {:e} {} {} {} {} [{}]\n",
                                  MyProcessorNumber, BaryonField[field][FieldIndex],
                                  InitialFluxes->LeftFluxes[field][dim][FluxIndex],
                                  RefinedFluxes->LeftFluxes[field][dim][FluxIndex],
                                  CorrectionAmountLeft, i, j, k, dim, field);
                            for (size_t undoIndex = 0; undoIndex < fieldNumberList.size();
                                 ++undoIndex) {
                              ffield = fieldNumberList[undoIndex];
                              // If the flux correction was already applied, then undo it.
                              if (undoIndex <= index) {
                                BaryonField[ffield][FieldIndex] -=
                                    (InitialFluxes->LeftFluxes[ffield][dim][FluxIndex] -
                                     RefinedFluxes->LeftFluxes[ffield][dim][FluxIndex]);
                              }
                              // Set the refined fluxes equal to the initial fluxes, so i
                              // that no further correction will be applied.
                              RefinedFluxes->LeftFluxes[ffield][dim][FluxIndex] =
                                  InitialFluxes->LeftFluxes[ffield][dim][FluxIndex];
                            }
                          } else {
                            if (debug)
                              enzo::print(
                                  "P({}) -- CFRFlS warn: {:e} {:e} {:e} {:e} {} {} {} {} [{}]\n",
                                  MyProcessorNumber, BaryonField[field][FieldIndex],
                                  InitialFluxes->LeftFluxes[field][dim][FluxIndex],
                                  RefinedFluxes->RightFluxes[field][dim][RefinedFluxIndex],
                                  CorrectionAmountLeft, i, j, k, dim, field);
                            for (size_t undoIndex = 0; undoIndex < fieldNumberList.size();
                                 ++undoIndex) {
                              ffield = fieldNumberList[undoIndex];
                              // If the flux correction was already applied, then undo it.
                              if (undoIndex <= index) {
                                BaryonField[ffield][FieldIndex] -=
                                    -(InitialFluxes->LeftFluxes[ffield][dim][FluxIndex] -
                                      RefinedFluxes->RightFluxes[ffield][dim][RefinedFluxIndex]);
                              }
                              // Set the refined fluxes equal to the initial fluxes, so i
                              // that no further correction will be applied.
                              RefinedFluxes->RightFluxes[ffield][dim][RefinedFluxIndex] =
                                  InitialFluxes->LeftFluxes[ffield][dim][FluxIndex];
                            }
                          }  // ENDELSE (SUBlingGrid == FALSE)
                        }  // ENDIF CorrectLeftBaryonField

                        if (CorrectRightBaryonField &&
                            BaryonField[field][FieldIndex + Offset] <= 0) {
                          if (SUBlingGrid == FALSE) {
                            if (debug)
                              enzo::print(
                                  "P({}) -- CFRFr warn: {:e} {:e} {:e} {:e} {} {} {} {} [{}]\n",
                                  MyProcessorNumber, BaryonField[field][FieldIndex],
                                  InitialFluxes->RightFluxes[field][dim][FluxIndex],
                                  RefinedFluxes->RightFluxes[field][dim][FluxIndex],
                                  CorrectionAmountRight, i, j, k, dim, field);
                            for (size_t undoIndex = 0; undoIndex < fieldNumberList.size();
                                 ++undoIndex) {
                              ffield = fieldNumberList[undoIndex];
                              // If the flux correction was already applied, then undo it.
                              if (undoIndex <= index) {
                                BaryonField[ffield][FieldIndex + Offset] -=
                                    -(InitialFluxes->RightFluxes[ffield][dim][FluxIndex] -
                                      RefinedFluxes->RightFluxes[ffield][dim][FluxIndex]);
                              }
                              // Set the refined fluxes equal to the initial fluxes, so i
                              // that no further correction will be applied.
                              RefinedFluxes->RightFluxes[ffield][dim][FluxIndex] =
                                  InitialFluxes->RightFluxes[ffield][dim][FluxIndex];
                            }
                          } else {
                            if (debug)
                              enzo::print(
                                  "P({}) -- CFRFrS warn: {:e} {:e} {:e} {:e} {} {} {} {} [{}]\n",
                                  MyProcessorNumber, BaryonField[field][FieldIndex],
                                  InitialFluxes->LeftFluxes[field][dim][FluxIndex],
                                  RefinedFluxes->RightFluxes[field][dim][RefinedFluxIndex],
                                  CorrectionAmountRight, i, j, k, dim, field);
                            for (size_t undoIndex = 0; undoIndex < fieldNumberList.size();
                                 ++undoIndex) {
                              ffield = fieldNumberList[undoIndex];
                              // If the flux correction was already applied, then undo it.
                              if (undoIndex <= index) {
                                BaryonField[ffield][FieldIndex + Offset] -=
                                    (InitialFluxes->RightFluxes[ffield][dim][FluxIndex] -
                                     RefinedFluxes->LeftFluxes[ffield][dim][RefinedFluxIndex]);
                              }
                              // Set the refined fluxes equal to the initial fluxes, so i
                              // that no further correction will be applied.
                              RefinedFluxes->LeftFluxes[ffield][dim][RefinedFluxIndex] =
                                  InitialFluxes->RightFluxes[ffield][dim][FluxIndex];
                            }
                          }
                        }  // ENDIF CorrectRightBaryonField
                      }
                    }  // for (i = Start[0]; i <= End[0]; i++)
                  }  // for (j = Start[1]; j <= End[1]; j++)
                }  // for (k = Start[2]; k <= End[2]; k++)
              }  // for (size_t index = 0; index < fieldNumberList.size(); ++index)
            }

            if (Coordinate == Cylindrical) {
              FLOAT xr, xl, xc, geofacr, geofacl;
              for (size_t index = 0; index < fieldNumberList.size(); ++index) {
                field = fieldNumberList[index];
                for (k = Start[2]; k <= End[2]; k++) {
                  for (j = Start[1]; j <= End[1]; j++) {
                    for (i = Start[0]; i <= End[0]; i++) {
                      /* Compute indexes. */
                      FieldIndex = (k * GridDimension[1] + j) * GridDimension[0] + i;
                      FluxIndex =
                          ((k - Start[2]) * Dim[1] + (j - Start[1])) * Dim[0] + (i - Start[0]);
                      GridFluxIndex = (i - GridFluxStartIndex[0]) +
                                      (j - GridFluxStartIndex[1]) * GridFluxDim[0] +
                                      (k - GridFluxStartIndex[2]) * GridFluxDim[1] * GridFluxDim[0];
                      if (dim == 0) {
                        /* Left side */
                        xr = CellLeftEdge[0][i] + CellWidth[0][i];
                        xc = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
                        geofacr = xr / xc;
                        BaryonField[field][FieldIndex] +=
                            (InitialFluxes->LeftFluxes[field][dim][FluxIndex] -
                             RefinedFluxes->LeftFluxes[field][dim][FluxIndex]) *
                            geofacr;

                        /* Right side */
                        xl = CellLeftEdge[0][i + Offset];
                        xc = xl + 0.5 * CellWidth[0][i + Offset];
                        geofacl = xl / xc;
                        BaryonField[field][FieldIndex + Offset] -=
                            (InitialFluxes->RightFluxes[field][dim][FluxIndex] -
                             RefinedFluxes->RightFluxes[field][dim][FluxIndex]) *
                            geofacl;
                      }
                      if (dim == 1) {
                        /* Left side */
                        BaryonField[field][FieldIndex] +=
                            (InitialFluxes->LeftFluxes[field][dim][FluxIndex] -
                             RefinedFluxes->LeftFluxes[field][dim][FluxIndex]);
                        /* Right side */
                        BaryonField[field][FieldIndex + Offset] -=
                            (InitialFluxes->RightFluxes[field][dim][FluxIndex] -
                             RefinedFluxes->RightFluxes[field][dim][FluxIndex]);
                      }
                      if (dim == 2) {
                        /* Left side */
                        xc = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
                        BaryonField[field][FieldIndex] +=
                            (InitialFluxes->LeftFluxes[field][dim][FluxIndex] -
                             RefinedFluxes->LeftFluxes[field][dim][FluxIndex]) *
                            xc;
                        /* Right side */
                        xl = CellLeftEdge[0][i + Offset];
                        xc = xl + 0.5 * CellWidth[0][i + Offset];
                        BaryonField[field][FieldIndex + Offset] -=
                            (InitialFluxes->RightFluxes[field][dim][FluxIndex] -
                             RefinedFluxes->RightFluxes[field][dim][FluxIndex]) *
                            xc;
                      }
                      /* Check for positivity and undo flux correction if negative */
                      if ((FieldType[field] == Density || FieldType[field] == TotalEnergy ||
                           FieldType[field] == InternalEnergy ||
                           (FieldType[field] >= ElectronDensity &&
                            FieldType[field] <= ExtraType1)) &&
                          BaryonField[field][FieldIndex] <= 0) {
                        /*if (debug) {
		    printf("CFRFl warn: %e %e %e %" ISYM " %" ISYM " %" ISYM " %" ISYM " [%" ISYM "]\n",
			   BaryonField[field][FieldIndex],
			   InitialFluxes->LeftFluxes[field][dim][FluxIndex],
			   RefinedFluxes->LeftFluxes[field][dim][FluxIndex],
			   i, j, k, dim, field);
			   }*/
                        /* If new density & energy is < 0 then undo the flux correction. */
                        for (size_t undoIndex = 0; undoIndex < fieldNumberList.size();
                             ++undoIndex) {
                          ffield = fieldNumberList[undoIndex];
                          if (undoIndex <= index) {
                            BaryonField[ffield][FieldIndex] -=
                                (InitialFluxes->LeftFluxes[ffield][dim][FluxIndex] -
                                 RefinedFluxes->LeftFluxes[ffield][dim][FluxIndex]);
                          }
                          RefinedFluxes->LeftFluxes[ffield][dim][FluxIndex] =
                              InitialFluxes->LeftFluxes[ffield][dim][FluxIndex];
                        }
                      }
                      if ((FieldType[field] == Density || FieldType[field] == TotalEnergy ||
                           FieldType[field] == InternalEnergy ||
                           (FieldType[field] >= ElectronDensity &&
                            FieldType[field] <= ExtraType1)) &&
                          BaryonField[field][FieldIndex + Offset] <= 0.0) {
                        /*if (debug) {
		    printf("CFRFr warn: %e %e %e %" ISYM " %" ISYM " %" ISYM " %" ISYM " (%" ISYM ") [%" ISYM "]\n",
			   BaryonField[field][FieldIndex + Offset],
			   InitialFluxes->RightFluxes[field][dim][FluxIndex],
			   RefinedFluxes->RightFluxes[field][dim][FluxIndex],
			   i, j, k, dim, Offset, field);
			   }*/
                        /* If new density & energy is < 0 then undo the flux correction. */
                        for (size_t undoIndex = 0; undoIndex < fieldNumberList.size();
                             ++undoIndex) {
                          ffield = fieldNumberList[undoIndex];
                          if (undoIndex <= index) {
                            BaryonField[ffield][FieldIndex + Offset] +=
                                (InitialFluxes->RightFluxes[ffield][dim][FluxIndex] -
                                 RefinedFluxes->RightFluxes[ffield][dim][FluxIndex]);
                          }
                          RefinedFluxes->RightFluxes[ffield][dim][FluxIndex] =
                              InitialFluxes->RightFluxes[ffield][dim][FluxIndex];
                        }
                      }
                    }  // i
                  }  // j
                }  // k
              }
            }  // if (Cylindrical)

            /* Return faces to original quantity. */

            if (HydroMethod != Zeus_Hydro) {
              for (field = 0; field < NumberOfBaryonFields; field++) {
                if (MakeFieldConservative(FieldType[field])) {
                  if (RadiativeCooling == 0 ||
                      (FieldType[field] != TotalEnergy && FieldType[field] != InternalEnergy)) {
                    for (k = Start[2]; k <= End[2]; k++) {
                      for (j = Start[1]; j <= End[1]; j++) {
                        index = (k * GridDimension[1] + j) * GridDimension[0] + Start[0];
                        for (i = Start[0]; i <= End[0]; i++, index++) {
                          BaryonField[field][index] /= BaryonField[DensNum][index];
                          BaryonField[field][index + Offset] /=
                              BaryonField[DensNum][index + Offset];
                        }
                      }
                    }
                  }
                }
              }
            }

            /* If appropriate, restore consistency between total and internal
	     energy in corrected faces. */

            if (DualEnergyFormalism == TRUE) {
              Real B2 = 0.0;
              for (k = Start[2]; k <= End[2]; k++)
                for (j = Start[1]; j <= End[1]; j++) {
                  i1 = (k * GridDimension[1] + j) * GridDimension[0] + Start[0];
                  i2 = i1 + Offset;
                  for (i = Start[0]; i <= End[0]; i++, i1++, i2++) {
                    BaryonField[GENum][i1] = enzo::max(BaryonField[GENum][i1], tiny_number);
                    BaryonField[GENum][i2] = enzo::max(BaryonField[GENum][i2], tiny_number);
                    BaryonField[TENum][i1] = BaryonField[GENum][i1] + 0.5 *
                                                                          BaryonField[Vel1Num][i1] *
                                                                          BaryonField[Vel1Num][i1];
                    BaryonField[TENum][i2] = BaryonField[GENum][i2] + 0.5 *
                                                                          BaryonField[Vel1Num][i2] *
                                                                          BaryonField[Vel1Num][i2];
                    if (GridRank > 1) {
                      BaryonField[TENum][i1] +=
                          0.5 * BaryonField[Vel2Num][i1] * BaryonField[Vel2Num][i1];
                      BaryonField[TENum][i2] +=
                          0.5 * BaryonField[Vel2Num][i2] * BaryonField[Vel2Num][i2];
                    }
                    if (GridRank > 2) {
                      BaryonField[TENum][i1] +=
                          0.5 * BaryonField[Vel3Num][i1] * BaryonField[Vel3Num][i1];
                      BaryonField[TENum][i2] +=
                          0.5 * BaryonField[Vel3Num][i2] * BaryonField[Vel3Num][i2];
                    }

                    if (UseMHD) {
                      B2 = enzo::pow(BaryonField[B1Num][i1], 2) +
                           enzo::pow(BaryonField[B2Num][i1], 2) +
                           enzo::pow(BaryonField[B3Num][i1], 2);
                      BaryonField[TENum][i1] += 0.5 * B2 / BaryonField[DensNum][i1];
                      B2 = enzo::pow(BaryonField[B1Num][i2], 2) +
                           enzo::pow(BaryonField[B2Num][i2], 2) +
                           enzo::pow(BaryonField[B3Num][i2], 2);
                      BaryonField[TENum][i2] += 0.5 * B2 / BaryonField[DensNum][i2];
                    }
                  }
                }  // end: loop over faces
            }  // end: if (DualEnergyFormalism)

            /* Multiply species by density to return from fractional to real
	       density. (see comments above regarding species). */

            if (FluxCorrection == 1) {
              for (field = 0; field < NumberOfBaryonFields; field++)
                if (((FieldType[field] >= ElectronDensity && FieldType[field] <= ExtraType1) ||
                     FieldType[field] == MetalSNIaDensity ||
                     FieldType[field] == MetalSNIIDensity) &&
                    FieldTypeNoInterpolate(FieldType[field]) == FALSE &&
                    FieldTypeIsRadiation(FieldType[field]) == FALSE)
                  for (k = Start[2]; k <= End[2]; k++)
                    for (j = Start[1]; j <= End[1]; j++) {
                      index = (k * GridDimension[1] + j) * GridDimension[0] + Start[0];
                      for (i = Start[0]; i <= End[0]; i++, index++) {
                        BaryonField[field][index] *= BaryonField[DensNum][index];
                        BaryonField[field][index + Offset] *= BaryonField[DensNum][index + Offset];
                      }
                    }
            }
          }  // else (!use_gpu_flux)

        }  // if( CorrectLeftBaryonField || CorrectRightBaryonField)

      }  // end: if GridDimension[dim] > 1
      /* delete Refined fluxes as they're not needed anymore (legacy non-slab allocations only;
         slab-backed fluxes are reused across subgrids and freed via DeleteFluxes). */

      if (RefinedFluxes->FluxHostSlab == nullptr && RefinedFluxes->FluxDeviceSlab == nullptr) {
        for (field = 0; field < NumberOfBaryonFields; field++) {
          delete[] RefinedFluxes->LeftFluxes[field][dim];
          delete[] RefinedFluxes->RightFluxes[field][dim];
          RefinedFluxes->LeftFluxes[field][dim] = NULL;
          RefinedFluxes->RightFluxes[field][dim] = NULL;
        }
      }

    }  // next dimension
#ifdef TRANSFER
    this->MarkRTFieldsDirty();
    this->MarkKdissH2IDirty();
#endif
  }  // Number of baryons fields > 0

  return SUCCESS;
}

bool EnzoGpuBatch::UpdateFromFinerGridsFluxLevelDevice(
    HierarchyEntry *Grids[], const Eint *local_flux_grids, Eint nloc_flux,
    Eint NumberOfSubgrids[], fluxes **SubgridFluxesEstimate[],
    LevelHierarchyEntry *SUBlingList[], TopGridData *MetaData) {
  if (!enzo::target::gpu_active() || !UseHydro || Coordinate != Cartesian) {
    return false;
  }
  if (nloc_flux <= 0) {
    return true;
  }

  struct PairEntry {
    grid *parent;
    grid *child;
    fluxes *init_flux;
    fluxes *bf_flux;
    bool is_subling;
  };

  std::vector<PairEntry> pairs;
  pairs.reserve(static_cast<std::size_t>(nloc_flux) * 4u);
  std::vector<grid *> touched_parents;
  touched_parents.reserve(static_cast<std::size_t>(nloc_flux));

  Eint ref_rank = -1;
  Eint ref_nbf = -1;
  Eint ref_ft[MAX_NUMBER_OF_BARYON_FIELDS];
  Eint DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
  Eint B1Num = 0, B2Num = 0, B3Num = 0;

  for (Eint idx = 0; idx < nloc_flux; ++idx) {
    const Eint g1 = local_flux_grids[idx];
    grid *parent = Grids[g1]->GridData;
    if (parent == nullptr || parent->ProcessorNumber != MyProcessorNumber) {
      continue;
    }
    if (parent->NumberOfBaryonFields <= 0) {
      continue;
    }
    if (ref_nbf < 0) {
      ref_rank = parent->GridRank;
      ref_nbf = parent->NumberOfBaryonFields;
      for (Eint f = 0; f < ref_nbf; ++f) {
        ref_ft[f] = parent->FieldType[f];
      }
      if (parent->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum,
                                             B1Num, B2Num, B3Num) == FAIL) {
        return false;
      }
    } else {
      if (parent->GridRank != ref_rank || parent->NumberOfBaryonFields != ref_nbf) {
        return false;
      }
      for (Eint f = 0; f < ref_nbf; ++f) {
        if (parent->FieldType[f] != ref_ft[f]) {
          return false;
        }
      }
    }

    const Eint bf_slot = NumberOfSubgrids[g1] - 1;
    fluxes *bf_flux = (bf_slot >= 0) ? SubgridFluxesEstimate[g1][bf_slot] : nullptr;
    bool parent_has_pair = false;

    HierarchyEntry *LocNextGrid = Grids[g1]->NextGridNextLevel;
    Eint loc_sub = 0;
    while (LocNextGrid != NULL) {
      grid *child = LocNextGrid->GridData;
      if (child != nullptr && child->ProcessorNumber == MyProcessorNumber) {
        if (child->NumberOfBaryonFields > 0) {
          if (child->NumberOfBaryonFields != ref_nbf || child->GridRank != ref_rank) {
            return false;
          }
          if (child->BoundaryFluxes == NULL) {
            child->PrepareBoundaryFluxes();
          }
          if (!child->BoundaryFluxes->FluxDeviceValid ||
              child->BoundaryFluxes->FluxDeviceSlab == nullptr) {
            return false;
          }
          fluxes *init_f = SubgridFluxesEstimate[g1][loc_sub];
          if (init_f == nullptr) {
            return false;
          }
          pairs.push_back({parent, child, init_f, bf_flux, false});
          parent_has_pair = true;
        }
      }
      LocNextGrid = LocNextGrid->NextGridThisLevel;
      loc_sub++;
    }

    LevelHierarchyEntry *LocNextEntry = SUBlingList[g1];
    while (LocNextEntry != NULL) {
      if (LocNextEntry->GridHierarchyEntry->ParentGrid != Grids[g1]) {
        grid *child = LocNextEntry->GridData;
        if (child != nullptr && child->ProcessorNumber == MyProcessorNumber) {
          if (child->NumberOfBaryonFields > 0) {
            if (child->NumberOfBaryonFields != ref_nbf || child->GridRank != ref_rank) {
              return false;
            }
            if (child->BoundaryFluxes == NULL) {
              child->PrepareBoundaryFluxes();
            }
            if (!child->BoundaryFluxes->FluxDeviceValid ||
                child->BoundaryFluxes->FluxDeviceSlab == nullptr) {
              return false;
            }
            if (bf_flux == nullptr) {
              return false;
            }
            pairs.push_back({parent, child, bf_flux, bf_flux, true});
            parent_has_pair = true;
          }
        }
      }
      LocNextEntry = LocNextEntry->NextGridThisLevel;
    }

    if (parent_has_pair) {
      touched_parents.push_back(parent);
    }
  }

  if (pairs.empty() || ref_nbf <= 0) {
    return true;
  }

  /* Ensure device residency for all participating parents, children, and flux slabs */
  for (grid *parent : touched_parents) {
    parent->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }
  for (const PairEntry &pe : pairs) {
    RequireFluxesOnDevice(pe.child->BoundaryFluxes, ref_rank, ref_nbf,
                          enzo::target::AccessMode::kReadOnly);
    RequireFluxesOnDevice(pe.init_flux, ref_rank, ref_nbf, enzo::target::AccessMode::kReadOnly);
    if (pe.bf_flux != nullptr) {
      RequireFluxesOnDevice(pe.bf_flux, ref_rank, ref_nbf, enzo::target::AccessMode::kReadWrite);
    }
    if (pe.init_flux->FluxDeviceSlab == nullptr ||
        pe.child->BoundaryFluxes->FluxDeviceSlab == nullptr) {
      return false;
    }
  }

  /* Build shared FluxCorrectMeta once for the entire level */
  FluxCorrectMeta h_meta{};
  h_meta.nfields = ref_nbf;
  std::vector<Eint> fieldNumberList;
  fieldNumberList.reserve(static_cast<std::size_t>(ref_nbf));
  if (ref_ft[DensNum] == Density) {
    fieldNumberList.push_back(DensNum);
  }
  if (RadiativeCooling == 0) {
    if (ref_ft[TENum] == TotalEnergy) {
      fieldNumberList.push_back(TENum);
    }
    if (ref_ft[GENum] == InternalEnergy) {
      fieldNumberList.push_back(GENum);
    }
  }
  if (FluxCorrection == 2) {
    for (Eint f = 0; f < ref_nbf; ++f) {
      if (ref_ft[f] >= ElectronDensity && ref_ft[f] <= ExtraType1) {
        fieldNumberList.push_back(f);
      }
    }
  }
  for (Eint f = 0; f < ref_nbf; ++f) {
    if (FieldTypeNoInterpolate(ref_ft[f]) == FALSE && ref_ft[f] != Density &&
        ref_ft[f] != TotalEnergy && ref_ft[f] != InternalEnergy && ref_ft[f] < ElectronDensity &&
        ref_ft[f] != DrivingField1 && ref_ft[f] != DrivingField2 && ref_ft[f] != DrivingField3 &&
        ref_ft[f] != GravPotential && ref_ft[f] != DebugField) {
      fieldNumberList.push_back(f);
    }
  }
  h_meta.nlist = static_cast<Eint>(fieldNumberList.size());
  for (Eint fi = 0; fi < h_meta.nlist; ++fi) {
    const Eint fld = fieldNumberList[static_cast<std::size_t>(fi)];
    h_meta.list[fi] = fld;
    h_meta.is_color_density[fi] =
        (FieldTypeIsDensity(ref_ft[fld]) == TRUE && ref_ft[fld] != Density) ? 1 : 0;
    h_meta.is_pos_check[fi] =
        (ref_ft[fld] == Density || ref_ft[fld] == TotalEnergy || ref_ft[fld] == InternalEnergy)
            ? 1
            : 0;
  }
  for (Eint f = 0; f < ref_nbf; ++f) {
    h_meta.is_cons_scale[f] =
        (HydroMethod != Zeus_Hydro &&
         (RadiativeCooling == 0 || (ref_ft[f] != TotalEnergy && ref_ft[f] != InternalEnergy)) &&
         MakeFieldConservative(ref_ft[f]))
            ? 1
            : 0;
    h_meta.is_species_scale[f] =
        (FluxCorrection == 1 &&
         ((ref_ft[f] >= ElectronDensity && ref_ft[f] <= ExtraType1) ||
          ref_ft[f] == MetalSNIaDensity || ref_ft[f] == MetalSNIIDensity) &&
         FieldTypeNoInterpolate(ref_ft[f]) == FALSE && FieldTypeIsRadiation(ref_ft[f]) == FALSE)
            ? 1
            : 0;
  }

  /* Collect boundary-flux tasks and 12 race-free baryon-correction buckets:
     bucket = (is_subling ? 6 : 0) + dim * 2 + side */
  std::vector<UfgBfTask> h_bf_tasks;
  std::vector<UfgCellTask> h_buckets[12];
  h_bf_tasks.reserve(pairs.size() * 2u);
  for (Eint b = 0; b < 12; ++b) {
    h_buckets[b].reserve(pairs.size());
  }

  for (const PairEntry &pe : pairs) {
    grid *parent = pe.parent;
    grid *child = pe.child;
    fluxes *InitialFluxes = pe.init_flux;
    fluxes *BoundaryFluxesThisTimeStep = pe.bf_flux;
    const bool is_subling = pe.is_subling;

    Eint rf[MAX_DIMENSION] = {1, 1, 1};
    parent->ComputeRefinementFactors(child, rf);
    for (Eint i = ref_rank; i < MAX_DIMENSION; ++i) {
      rf[i] = 1;
    }
    const Eint total_ref = rf[0] * rf[1] * rf[2];
    const Real dArea = Real(1.0) / static_cast<Real>(total_ref);

    for (Eint dim = 0; dim < ref_rank; ++dim) {
      if (parent->GridDimension[dim] <= 1 || child->GridDimension[dim] <= 1) {
        continue;
      }

      Eint child_dims[3] = {1, 1, 1};
      std::int64_t ref_lstart[3] = {0, 0, 0}, ref_lend[3] = {0, 0, 0};
      std::int64_t ref_rstart[3] = {0, 0, 0}, ref_rend[3] = {0, 0, 0};
      for (Eint i = 0; i < ref_rank; ++i) {
        child_dims[i] =
            static_cast<Eint>(child->BoundaryFluxes->LeftFluxEndGlobalIndex[dim][i] -
                              child->BoundaryFluxes->LeftFluxStartGlobalIndex[dim][i] + 1);
        ref_lstart[i] = child->BoundaryFluxes->LeftFluxStartGlobalIndex[dim][i] / rf[i];
        ref_lend[i] = child->BoundaryFluxes->LeftFluxEndGlobalIndex[dim][i] / rf[i];
        ref_rstart[i] = child->BoundaryFluxes->RightFluxStartGlobalIndex[dim][i] / rf[i];
        ref_rend[i] = child->BoundaryFluxes->RightFluxEndGlobalIndex[dim][i] / rf[i];
      }

      if (!is_subling) {
        for (Eint j = 0; j < ref_rank; ++j) {
          if (InitialFluxes->LeftFluxStartGlobalIndex[dim][j] != ref_lstart[j] ||
              InitialFluxes->LeftFluxEndGlobalIndex[dim][j] != ref_lend[j]) {
            ENZO_FAIL("InitialFluxes & RefinedFluxes are different (GPU UFG batch).\n");
          }
        }
      }

      bool corr_left_b = true;
      bool corr_right_b = true;
      Eint ref_off[3] = {0, 0, 0};
      Eint init_off[3] = {0, 0, 0};

      if (is_subling) {
        const std::int64_t GlobalDim = enzo::nint<std::int64_t>(
            (DomainRightEdge[dim] - DomainLeftEdge[dim]) / parent->CellWidth[dim][0]);
        if (ref_lstart[dim] == 0 && MetaData->LeftFaceBoundaryCondition[dim] == periodic) {
          ref_lstart[dim] = GlobalDim - 1;
          ref_lend[dim] = GlobalDim - 1;
        } else {
          ref_lstart[dim]--;
          ref_lend[dim]--;
        }
        if (ref_rstart[dim] == GlobalDim - 1 &&
            MetaData->RightFaceBoundaryCondition[dim] == periodic) {
          ref_rstart[dim] = 0;
          ref_rend[dim] = 0;
        } else {
          ref_rstart[dim]++;
          ref_rend[dim]++;
        }
        corr_right_b = (InitialFluxes->RightFluxStartGlobalIndex[dim][dim] == ref_lstart[dim]);
        corr_left_b = (InitialFluxes->LeftFluxStartGlobalIndex[dim][dim] == ref_rstart[dim]);
        for (Eint i = 0; i < ref_rank; ++i) {
          ref_off[i] = static_cast<Eint>(enzo::max<std::int64_t>(
              InitialFluxes->LeftFluxStartGlobalIndex[dim][i] - ref_lstart[i], 0));
        }
        ref_lstart[dim] = 0;
        ref_off[dim] = 0;
      }

      if (!corr_left_b && !corr_right_b) {
        continue;
      }

      Eint Start[3] = {0, 0, 0};
      Eint End[3] = {0, 0, 0};
      for (Eint i = 0; i < ref_rank; ++i) {
        const std::int64_t grid_off = enzo::nint<std::int64_t>(
            (parent->CellLeftEdge[i][0] - DomainLeftEdge[i]) / parent->CellWidth[i][0]);
        Start[i] = static_cast<Eint>(
            enzo::max(InitialFluxes->LeftFluxStartGlobalIndex[dim][i], ref_lstart[i]) - grid_off);
        End[i] = static_cast<Eint>(
            enzo::min(InitialFluxes->LeftFluxEndGlobalIndex[dim][i], ref_lend[i]) - grid_off);
      }
      Start[dim] = enzo::max(Start[dim] - 1, 0);
      End[dim] = Start[dim];

      Eint Dim[3] = {End[0] - Start[0] + 1, End[1] - Start[1] + 1, End[2] - Start[2] + 1};
      Eint Offset = static_cast<Eint>(InitialFluxes->RightFluxStartGlobalIndex[dim][dim] -
                                      InitialFluxes->LeftFluxStartGlobalIndex[dim][dim] + 2);
      Offset = enzo::min(Offset, parent->GridDimension[dim] - 1);

      if (is_subling) {
        Offset -= 2;
        Start[dim]++;
        End[dim]++;
        for (Eint i = 0; i < ref_rank; ++i) {
          if (i != dim) {
            Dim[i] = parent->GridEndIndex[i] - parent->GridStartIndex[i] + 1;
            init_off[i] = static_cast<Eint>(enzo::max<std::int64_t>(
                ref_lstart[i] - InitialFluxes->LeftFluxStartGlobalIndex[dim][i], 0));
          } else {
            Dim[i] = 1;
            init_off[i] = 0;
          }
        }
      }

      bool corr_left_bf = false;
      bool corr_right_bf = false;
      if (Start[dim] == parent->GridStartIndex[dim] - 1) {
        corr_left_bf = true;
        corr_left_b = false;
      }
      if (Start[dim] + Offset == parent->GridEndIndex[dim] + 1) {
        corr_right_bf = true;
        corr_right_b = false;
      }

      const Eint nx = End[0] - Start[0] + 1;
      const Eint ny = End[1] - Start[1] + 1;
      const Eint nz = End[2] - Start[2] + 1;
      if (nx <= 0 || ny <= 0 || nz <= 0) {
        continue;
      }

      const Eint rx = (dim == 0) ? 1 : rf[0];
      const Eint ry = (dim == 1) ? 1 : rf[1];
      const Eint rz = (dim == 2) ? 1 : rf[2];

      if ((corr_left_bf || corr_right_bf) && CorrectParentBoundaryFlux &&
          BoundaryFluxesThisTimeStep != nullptr &&
          BoundaryFluxesThisTimeStep->FluxDeviceSlab != nullptr && h_meta.nlist > 0) {
        Eint gfs[3] = {parent->GridStartIndex[0], parent->GridStartIndex[1],
                       parent->GridStartIndex[2]};
        Eint gfd[3] = {parent->GridEndIndex[0] - parent->GridStartIndex[0] + 1,
                       parent->GridEndIndex[1] - parent->GridStartIndex[1] + 1,
                       parent->GridEndIndex[2] - parent->GridStartIndex[2] + 1};
        gfs[dim] = Start[dim];
        gfd[dim] = 1;
        auto push_bf = [&](Eint side) {
          UfgBfTask bt{};
          bt.d_bf = BoundaryFluxesThisTimeStep->FluxDeviceSlab;
          bt.d_child_flux = child->BoundaryFluxes->FluxDeviceSlab;
          bt.bf_dim_off = BoundaryFluxesThisTimeStep->FluxDimOffset[dim];
          bt.bf_face = static_cast<std::size_t>(BoundaryFluxesThisTimeStep->FluxFaceSize[dim]);
          bt.src_dim_off = child->BoundaryFluxes->FluxDimOffset[dim];
          bt.src_face = static_cast<std::size_t>(child->BoundaryFluxes->FluxFaceSize[dim]);
          bt.bf_nf = BoundaryFluxesThisTimeStep->FluxNumFields;
          bt.src_nf = child->BoundaryFluxes->FluxNumFields;
          bt.d0 = child_dims[0];
          bt.d1 = child_dims[1];
          bt.rx = rx;
          bt.ry = ry;
          bt.rz = rz;
          bt.nx = nx;
          bt.ny = ny;
          bt.nz = nz;
          bt.s0 = Start[0];
          bt.s1 = Start[1];
          bt.s2 = Start[2];
          bt.gfs0 = gfs[0];
          bt.gfs1 = gfs[1];
          bt.gfs2 = gfs[2];
          bt.gfd0 = gfd[0];
          bt.gfd1 = gfd[1];
          bt.side = side;
          bt.dArea = dArea;
          h_bf_tasks.push_back(bt);
        };
        if (corr_left_bf) {
          push_bf(0);
        }
        if (corr_right_bf) {
          push_bf(1);
        }
      }

      if (corr_left_b || corr_right_b) {
        Eint cell_offset = Offset;
        for (Eint i = 0; i < dim; ++i) {
          cell_offset *= parent->GridDimension[i];
        }
        auto push_cell = [&](Eint side) {
          UfgCellTask ct{};
          ct.d_slab = parent->GetDeviceBaryonSlab();
          ct.d_init = InitialFluxes->FluxDeviceSlab;
          ct.d_child_flux = child->BoundaryFluxes->FluxDeviceSlab;
          ct.fstride = static_cast<std::size_t>(parent->GetBaryonFieldStride());
          ct.init_dim_off = InitialFluxes->FluxDimOffset[dim];
          ct.init_face = static_cast<std::size_t>(InitialFluxes->FluxFaceSize[dim]);
          ct.src_dim_off = child->BoundaryFluxes->FluxDimOffset[dim];
          ct.src_face = static_cast<std::size_t>(child->BoundaryFluxes->FluxFaceSize[dim]);
          ct.init_nf = InitialFluxes->FluxNumFields;
          ct.src_nf = child->BoundaryFluxes->FluxNumFields;
          ct.gd0 = parent->GridDimension[0];
          ct.gd1 = parent->GridDimension[1];
          ct.s0 = Start[0];
          ct.s1 = Start[1];
          ct.s2 = Start[2];
          ct.cell_offset = cell_offset;
          ct.nx = nx;
          ct.ny = ny;
          ct.nz = nz;
          ct.dim0 = Dim[0];
          ct.dim1 = Dim[1];
          ct.ioff0 = init_off[0];
          ct.ioff1 = init_off[1];
          ct.ioff2 = init_off[2];
          ct.roff0 = ref_off[0];
          ct.roff1 = ref_off[1];
          ct.roff2 = ref_off[2];
          ct.d0 = child_dims[0];
          ct.d1 = child_dims[1];
          ct.rx = rx;
          ct.ry = ry;
          ct.rz = rz;
          ct.side = side;
          ct.is_subling = is_subling ? 1 : 0;
          ct.dArea = dArea;
          const Eint b = (is_subling ? 6 : 0) + dim * 2 + side;
          h_buckets[b].push_back(ct);
        };
        if (corr_left_b) {
          push_cell(0);
        }
        if (corr_right_b) {
          push_cell(1);
        }
      }
    }
  }

  /* Flatten 12 buckets into contiguous task + prefix-sum arrays */
  std::vector<UfgCellTask> h_cell_tasks;
  std::size_t total_ct = 0;
  for (Eint b = 0; b < 12; ++b) {
    total_ct += h_buckets[b].size();
  }
  h_cell_tasks.reserve(total_ct);
  std::vector<std::size_t> h_cell_offs;
  h_cell_offs.reserve(total_ct + 1u);
  h_cell_offs.push_back(0);

  Eint bucket_t_beg[12] = {};
  Eint bucket_t_end[12] = {};
  std::size_t bucket_f_beg[12] = {};
  std::size_t bucket_f_end[12] = {};
  std::size_t cell_face_acc = 0;
  for (Eint b = 0; b < 12; ++b) {
    bucket_t_beg[b] = static_cast<Eint>(h_cell_tasks.size());
    bucket_f_beg[b] = cell_face_acc;
    for (const UfgCellTask &ct : h_buckets[b]) {
      h_cell_tasks.push_back(ct);
      cell_face_acc += static_cast<std::size_t>(ct.nx) * static_cast<std::size_t>(ct.ny) *
                       static_cast<std::size_t>(ct.nz);
      h_cell_offs.push_back(cell_face_acc);
    }
    bucket_t_end[b] = static_cast<Eint>(h_cell_tasks.size());
    bucket_f_end[b] = cell_face_acc;
  }

  std::vector<std::size_t> h_bf_offs;
  h_bf_offs.reserve(h_bf_tasks.size() + 1u);
  h_bf_offs.push_back(0);
  std::size_t total_bf_faces = 0;
  for (const UfgBfTask &bt : h_bf_tasks) {
    total_bf_faces += static_cast<std::size_t>(bt.nx) * static_cast<std::size_t>(bt.ny) *
                      static_cast<std::size_t>(bt.nz);
    h_bf_offs.push_back(total_bf_faces);
  }

  if (total_bf_faces == 0 && cell_face_acc == 0) {
#ifdef TRANSFER
    for (grid *parent : touched_parents) {
      parent->MarkRTFieldsDirty();
      parent->MarkKdissH2IDirty();
    }
#endif
    return true;
  }

  /* Pack FluxCorrectMeta + bf tasks/offs + cell tasks/offs into 1 device slab + 1 H2D */
  auto align16 = [](std::size_t n) noexcept -> std::size_t { return (n + 15u) & ~std::size_t(15u); };
  const std::size_t meta_bytes = sizeof(FluxCorrectMeta);
  const std::size_t bft_bytes = h_bf_tasks.size() * sizeof(UfgBfTask);
  const std::size_t bfo_bytes = h_bf_offs.size() * sizeof(std::size_t);
  const std::size_t ct_bytes = h_cell_tasks.size() * sizeof(UfgCellTask);
  const std::size_t co_bytes = h_cell_offs.size() * sizeof(std::size_t);

  std::size_t pack_off = 0;
  const std::size_t off_meta = pack_off;
  pack_off = align16(pack_off + meta_bytes);
  const std::size_t off_bft = pack_off;
  pack_off = align16(pack_off + bft_bytes);
  const std::size_t off_bfo = pack_off;
  pack_off = align16(pack_off + bfo_bytes);
  const std::size_t off_ct = pack_off;
  pack_off = align16(pack_off + ct_bytes);
  const std::size_t off_co = pack_off;
  pack_off = align16(pack_off + co_bytes);
  const std::size_t pack_bytes = pack_off;

  thread_local std::vector<std::uint8_t> h_pack;
  if (h_pack.size() < pack_bytes) {
    h_pack.resize(pack_bytes);
  }
  std::memcpy(h_pack.data() + off_meta, &h_meta, meta_bytes);
  if (bft_bytes > 0) {
    std::memcpy(h_pack.data() + off_bft, h_bf_tasks.data(), bft_bytes);
  }
  if (bfo_bytes > 0) {
    std::memcpy(h_pack.data() + off_bfo, h_bf_offs.data(), bfo_bytes);
  }
  if (ct_bytes > 0) {
    std::memcpy(h_pack.data() + off_ct, h_cell_tasks.data(), ct_bytes);
  }
  if (co_bytes > 0) {
    std::memcpy(h_pack.data() + off_co, h_cell_offs.data(), co_bytes);
  }

  std::uint8_t *d_pack =
      static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(pack_bytes));
  enzo::device_pool::memcpy_h2d(d_pack, h_pack.data(), pack_bytes, 0,
                                enzo::target::FieldGroupIndex::kCount);

  const FluxCorrectMeta *d_meta = reinterpret_cast<const FluxCorrectMeta *>(d_pack + off_meta);
  const UfgBfTask *d_bft = reinterpret_cast<const UfgBfTask *>(d_pack + off_bft);
  const std::size_t *d_bfo = reinterpret_cast<const std::size_t *>(d_pack + off_bfo);
  const UfgCellTask *d_ct = reinterpret_cast<const UfgCellTask *>(d_pack + off_ct);
  const std::size_t *d_co = reinterpret_cast<const std::size_t *>(d_pack + off_co);

  /* Pass 0: Batched BoundaryFluxesThisTimeStep update */
  if (total_bf_faces > 0) {
    const Eint nbf_tasks = static_cast<Eint>(h_bf_tasks.size());
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_meta, d_bft, d_bfo)
#endif
    for (std::size_t fidx_g = 0; fidx_g < total_bf_faces; ++fidx_g) {
      const Eint ti = ufg_find_task(d_bfo, 0, nbf_tasks - 1, fidx_g);
      const UfgBfTask &t = d_bft[ti];
      const Eint fpos = static_cast<Eint>(fidx_g - d_bfo[ti]);
      const Eint nplane = t.nx * t.ny;
      const Eint kk = fpos / nplane;
      const Eint rem = fpos - kk * nplane;
      const Eint jj = rem / t.nx;
      const Eint ii = rem - jj * t.nx;
      const std::size_t gfidx = static_cast<std::size_t>(
          (t.s0 + ii - t.gfs0) + (t.s1 + jj - t.gfs1) * t.gfd0 +
          (t.s2 + kk - t.gfs2) * t.gfd1 * t.gfd0);
      const Eint nlist = d_meta->nlist;
      for (Eint fi = 0; fi < nlist; ++fi) {
        const Eint fld = d_meta->list[fi];
        const Real ref_val = ufg_project_flux(t.d_child_flux, t.src_dim_off, t.src_face, t.src_nf,
                                              t.side, fld, ii, jj, kk, t.d0, t.d1, t.rx, t.ry,
                                              t.rz, t.dArea);
        const std::size_t dst_idx =
            t.bf_dim_off + static_cast<std::size_t>(t.side * t.bf_nf + fld) * t.bf_face + gfidx;
        t.d_bf[dst_idx] = ref_val;
      }
    }
  }

  /* Passes 1..12: Strictly race-free batched BaryonField corrections per (is_subling, dim, side) */
  const bool dual_e = (DualEnergyFormalism == TRUE);
  const bool use_mhd = (UseMHD != 0);
  const Eint rank = ref_rank;
  const Eint dens_f = DensNum;
  const Eint ge_f = GENum;
  const Eint te_f = TENum;
  const Eint v1_f = Vel1Num;
  const Eint v2_f = Vel2Num;
  const Eint v3_f = Vel3Num;
  const Eint b1_f = B1Num;
  const Eint b2_f = B2Num;
  const Eint b3_f = B3Num;
  const Real tiny_v = static_cast<Real>(tiny_number);
  const Real min_col = Real(1e-5) * static_cast<Real>(tiny_number);

  for (Eint b = 0; b < 12; ++b) {
    const std::size_t f_beg = bucket_f_beg[b];
    const std::size_t f_end = bucket_f_end[b];
    if (f_end <= f_beg) {
      continue;
    }
    const Eint t_lo = bucket_t_beg[b];
    const Eint t_hi = bucket_t_end[b] - 1;
    const std::size_t nwork = f_end - f_beg;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_meta, d_ct, d_co)
#endif
    for (std::size_t w = 0; w < nwork; ++w) {
      const std::size_t gpos = f_beg + w;
      const Eint ti = ufg_find_task(d_co, t_lo, t_hi, gpos);
      const UfgCellTask &t = d_ct[ti];
      const Eint fpos = static_cast<Eint>(gpos - d_co[ti]);
      const Eint nplane = t.nx * t.ny;
      const Eint kk = fpos / nplane;
      const Eint rem = fpos - kk * nplane;
      const Eint jj = rem / t.nx;
      const Eint ii = rem - jj * t.nx;

      const std::size_t idx_l =
          (static_cast<std::size_t>(t.s2 + kk) * static_cast<std::size_t>(t.gd1) +
           static_cast<std::size_t>(t.s1 + jj)) *
              static_cast<std::size_t>(t.gd0) +
          static_cast<std::size_t>(t.s0 + ii);
      const std::size_t cidx = (t.side == 0) ? idx_l : (idx_l + static_cast<std::size_t>(t.cell_offset));

      const std::size_t fidx = static_cast<std::size_t>(
          ((kk + t.ioff2) * t.dim1 + (jj + t.ioff1)) * t.dim0 + (ii + t.ioff0));
      const Eint pi = (t.is_subling != 0) ? (ii + t.roff0) : (ii + t.ioff0);
      const Eint pj = (t.is_subling != 0) ? (jj + t.roff1) : (jj + t.ioff1);
      const Eint pk = (t.is_subling != 0) ? (kk + t.roff2) : (kk + t.ioff2);
      const Eint init_side = t.side;
      const Eint ref_side = (t.is_subling != 0) ? (1 - t.side) : t.side;
      const Real sgn = ((t.side == 0) != (t.is_subling != 0)) ? Real(1.0) : Real(-1.0);

      Real *d_slab = t.d_slab;
      const std::size_t fstride = t.fstride;
      const Eint nf_tot = d_meta->nfields;
      const Eint nlist = d_meta->nlist;
      const Real rho0 = d_slab[static_cast<std::size_t>(dens_f) * fstride + cidx];

      for (Eint f = 0; f < nf_tot; ++f) {
        Real *fp = d_slab + static_cast<std::size_t>(f) * fstride;
        if (d_meta->is_cons_scale[f]) {
          fp[cidx] *= rho0;
        }
        if (d_meta->is_species_scale[f]) {
          fp[cidx] /= rho0;
        }
      }

      bool undo = false;
      for (Eint fi = 0; fi < nlist; ++fi) {
        if (undo) {
          break;
        }
        const Eint fld = d_meta->list[fi];
        Real *fp = d_slab + static_cast<std::size_t>(fld) * fstride;
        const Real init_v =
            t.d_init[t.init_dim_off +
                     static_cast<std::size_t>(init_side * t.init_nf + fld) * t.init_face + fidx];
        const Real ref_v = ufg_project_flux(t.d_child_flux, t.src_dim_off, t.src_face, t.src_nf,
                                            ref_side, fld, pi, pj, pk, t.d0, t.d1, t.rx, t.ry,
                                            t.rz, t.dArea);
        fp[cidx] += sgn * (init_v - ref_v);
        if (d_meta->is_color_density[fi] && fp[cidx] <= Real(0.0)) {
          fp[cidx] = min_col;
        } else if (d_meta->is_pos_check[fi] && fp[cidx] <= Real(0.0)) {
          for (Eint u = 0; u <= fi; ++u) {
            const Eint ufld = d_meta->list[u];
            const Real u_init =
                t.d_init[t.init_dim_off +
                         static_cast<std::size_t>(init_side * t.init_nf + ufld) * t.init_face +
                         fidx];
            const Real u_ref =
                ufg_project_flux(t.d_child_flux, t.src_dim_off, t.src_face, t.src_nf, ref_side,
                                 ufld, pi, pj, pk, t.d0, t.d1, t.rx, t.ry, t.rz, t.dArea);
            d_slab[static_cast<std::size_t>(ufld) * fstride + cidx] -= sgn * (u_init - u_ref);
          }
          undo = true;
        }
      }

      const Real rho1 = d_slab[static_cast<std::size_t>(dens_f) * fstride + cidx];
      for (Eint f = 0; f < nf_tot; ++f) {
        if (d_meta->is_cons_scale[f]) {
          d_slab[static_cast<std::size_t>(f) * fstride + cidx] /= rho1;
        }
      }

      if (dual_e) {
        Real ge = d_slab[static_cast<std::size_t>(ge_f) * fstride + cidx];
        if (ge < tiny_v) {
          ge = tiny_v;
          d_slab[static_cast<std::size_t>(ge_f) * fstride + cidx] = ge;
        }
        const Real vx = d_slab[static_cast<std::size_t>(v1_f) * fstride + cidx];
        const Real vy =
            (rank > 1) ? d_slab[static_cast<std::size_t>(v2_f) * fstride + cidx] : Real(0.0);
        const Real vz =
            (rank > 2) ? d_slab[static_cast<std::size_t>(v3_f) * fstride + cidx] : Real(0.0);
        const Real bx =
            use_mhd ? d_slab[static_cast<std::size_t>(b1_f) * fstride + cidx] : Real(0.0);
        const Real by =
            use_mhd ? d_slab[static_cast<std::size_t>(b2_f) * fstride + cidx] : Real(0.0);
        const Real bz =
            use_mhd ? d_slab[static_cast<std::size_t>(b3_f) * fstride + cidx] : Real(0.0);
        d_slab[static_cast<std::size_t>(te_f) * fstride + cidx] =
            enzo::eos::restore_total_energy(ge, rho1, vx, vy, vz, bx, by, bz, rank, use_mhd);
      }

      for (Eint f = 0; f < nf_tot; ++f) {
        if (d_meta->is_species_scale[f]) {
          d_slab[static_cast<std::size_t>(f) * fstride + cidx] *= rho1;
        }
      }
    }
  }

  enzo::device_pool::free_device_slab(d_pack, pack_bytes);

#ifdef TRANSFER
  for (grid *parent : touched_parents) {
    parent->MarkRTFieldsDirty();
    parent->MarkKdissH2IDirty();
  }
#endif
  return true;
}
