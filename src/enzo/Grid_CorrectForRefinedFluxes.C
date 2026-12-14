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
#include <vector>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoDevicePool.h"
#include "EnzoEOSPrimitives.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"

/* function prototypes */

Eint FindField(Eint f, Eint farray[], Eint n);
Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
Eint MakeFieldConservative(field_type field);

namespace {

struct FluxCorrectMeta {
  Eint nfields = 0;
  Eint nlist = 0;
  Eint list[MAX_NUMBER_OF_BARYON_FIELDS];
  Eint is_color_density[MAX_NUMBER_OF_BARYON_FIELDS];
  Eint is_pos_check[MAX_NUMBER_OF_BARYON_FIELDS];
  Eint is_cons_scale[MAX_NUMBER_OF_BARYON_FIELDS];
  Eint is_species_scale[MAX_NUMBER_OF_BARYON_FIELDS];
};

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
