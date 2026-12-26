/***********************************************************************
/
/  GRID CLASS (CORRECT SOLUTION GIVEN ORIGINAL AND REFINED FLUXES)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Robert Harkness
/  date:       January, 2003
/        Include extra fields beyond Metallicity!
/  modified2:  David Collins & Rick Wagner
/  date:       May, 2005
/        Include flux correction for outside grids.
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
#include <unordered_map>
#include <utility>
#include <vector>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoEOS.h"
#include "EnzoExec.h"
#include "EnzoLevelPipeline.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"

/* function prototypes */

int MakeFieldConservative(field_type field);

namespace {

// Target-resident metadata, batched task descriptors, and fine-to-coarse flux projection.
ENZO_BEGIN_DECLARE_TARGET

struct FluxCorrectMeta {
  int nfields = 0;
  int nlist = 0;
  int list[MAX_NUMBER_OF_BARYON_FIELDS];
  int is_color_density[MAX_NUMBER_OF_BARYON_FIELDS];
  int is_pos_check[MAX_NUMBER_OF_BARYON_FIELDS];
  int is_cons_scale[MAX_NUMBER_OF_BARYON_FIELDS];
  int is_species_scale[MAX_NUMBER_OF_BARYON_FIELDS];
};

struct UfgBfTask {
  Real *d_bf;
  const Real *d_child_flux;
  std::size_t bf_dim_off;
  std::size_t bf_face;
  std::size_t src_dim_off;
  std::size_t src_face;
  int bf_nf;
  int src_nf;
  int d0;
  int d1;
  int rx;
  int ry;
  int rz;
  int nx;
  int ny;
  int nz;
  int s0;
  int s1;
  int s2;
  int gfs0;
  int gfs1;
  int gfs2;
  int gfd0;
  int gfd1;
  int side;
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
  int init_nf;
  int src_nf;
  int gd0;
  int gd1;
  int s0;
  int s1;
  int s2;
  int cell_offset;
  int nx;
  int ny;
  int nz;
  int dim0;
  int dim1;
  int ioff0;
  int ioff1;
  int ioff2;
  int roff0;
  int roff1;
  int roff2;
  int d0;
  int d1;
  int rx;
  int ry;
  int rz;
  int side;
  int is_subling;
  Real dArea;
};

// Coarsen a child boundary-flux slab onto parent face cell (pi, pj, pk) by summing the
// (rx, ry, rz) fine sub-cells and weighting by dArea = 1 / (rx * ry * rz).
// Inputs use flattened face-slab indexing (src_dim_off, src_face, src_nf, side in {0, 1},
// field index fld, child face strides d0/d1) holding integrated fluxes in code units.
// Precondition: callable on host or OpenMP offload target with non-null, in-bounds d_src.
inline Real ufg_project_flux(const Real *d_src, std::size_t src_dim_off, std::size_t src_face,
                             int src_nf, int side, int fld, int pi, int pj, int pk, int d0, int d1,
                             int rx, int ry, int rz, Real dArea) noexcept {
  const std::size_t sbase = src_dim_off + static_cast<std::size_t>(side * src_nf + fld) * src_face;
  Real sum = Real(0.0);
  for (int ok = 0; ok < rz; ++ok) {
    const int sk = pk * rz + ok;
    for (int oj = 0; oj < ry; ++oj) {
      const int sj = pj * ry + oj;
      const std::size_t row = static_cast<std::size_t>(sk * d1 + sj) * static_cast<std::size_t>(d0);
      for (int oi = 0; oi < rx; ++oi) {
        sum += d_src[sbase + row + static_cast<std::size_t>(pi * rx + oi)];
      }
    }
  }
  return sum * dArea;
}

ENZO_END_DECLARE_TARGET

}  // namespace

// Purpose: Enforce conservative AMR refluxing on this grid using the difference between
// coarse-grid InitialFluxes and child/neighbor RefinedFluxes, replacing parent
// BoundaryFluxesThisTimeStep on faces that coincide with this grid's active boundary.
// Called from UpdateFromFinerGrids after finer grids finish advancing.
//
// Physics & Discretization (Berger & Colella 1989):
//   Across each active axis dim, left exterior cells add +(F_init - F_ref) and right cells
//   add -(F_init - F_ref). When SUBlingGrid == TRUE, InitialFluxes belongs to this grid and
//   RefinedFluxes belongs to the adjacent sibling, so signs reverse and left/right refined
//   faces swap. In cylindrical coordinates, radial faces (dim = 0) scale by r_face / r_c,
//   axial faces (dim = 1) stay unweighted, and azimuthal faces (dim = 2) scale by r_c.
//   Non-ZEUS primitive fields (excluding energy when RadiativeCooling != 0) are multiplied
//   by pre-correction density rho0 to reflux in conserved form and divided by post-correction
//   rho1 afterward. With FluxCorrection == 1, passive mass scalars divide by rho0 beforehand
//   and multiply by rho1 afterward to preserve mass fractions; FluxCorrection == 2 refluxes
//   species directly. Fluxes are area- and timestep-integrated in code units.
//
// Algorithm:
//   Step 1: Skip non-local or non-hydro grids, establish device/host residency, and locate
//           conserved, velocity, and MHD field indices.
//   Step 2: Loop over active axes, validate face bounds, wrap SUBling periodic indices, and
//           route parent-boundary faces to BoundaryFluxesThisTimeStep.
//   Step 3: Order Density, uncooled TotalEnergy/InternalEnergy, and optional species ahead
//           of remaining advected fields so positivity rollbacks stay order-independent.
//   Step 4: Apply pre-scaling, flux deltas, min_color flooring, positivity rollbacks,
//           inverse scaling, DualEnergyFormalism consistency, and species rescaling via
//           either the Cartesian GPU kernel or the CPU Cartesian/cylindrical loops.
//   Step 5: Free legacy non-slab RefinedFluxes arrays and mark RT/H2I fields dirty.
//
// Residency & Invariants:
//   Executes strictly on the owning rank (ProcessorNumber == MyProcessorNumber) with no MPI
//   collectives. GPU execution requires gpu_active() and Cartesian geometry; non-Cartesian
//   GPU builds stage baryons back to host. On the GPU path, rollback restores cell values
//   without mutating the read-only RefinedFluxes device slab.
int grid::CorrectForRefinedFluxes(fluxes *InitialFluxes, fluxes *RefinedFluxes,
                                  fluxes *BoundaryFluxesThisTimeStep, int SUBlingGrid,
                                  TopGridData *MetaData) {
  // Step 1: Return early for non-local/non-hydro grids; prepare residency and field IDs below.

  if (ProcessorNumber != MyProcessorNumber || !enzo::hydro::is_active(HydroMethod))
    return SUCCESS;

  // declarations

  int i1, i2, i, j, k, dim, field, ffield, index;
  int FieldIndex, FluxIndex, GridFluxIndex, Offset, RefinedFluxIndex;
  int End[MAX_DIMENSION], Start[MAX_DIMENSION];

  //Dimensions of Initial and Refined fluxes.  ("Dim" should be "InitialDim")
  int Dim[MAX_DIMENSION], RefinedDim[MAX_DIMENSION] = {0, 0, 0};

  //Dimension and Start Index for the ParentGrid (this grid) boundary flux.
  int GridFluxDim[MAX_DIMENSION], GridFluxStartIndex[MAX_DIMENSION];

  // Used for calculating position in the RefinedFlux and InitialFlux data structure.
  int RefinedOffset[MAX_DIMENSION] = {0, 0, 0}, InitialOffset[MAX_DIMENSION] = {0, 0, 0};

  //Internal flags: Correct the BaryonField
  int CorrectLeftBaryonField, CorrectRightBaryonField;
  //For correction of the Parent Grid (this grid) boundary flux.
  int CorrectLeftBoundaryFlux, CorrectRightBoundaryFlux;
  Real CorrectionAmountLeft = 0.0, CorrectionAmountRight = 0.0;
  // Floor for colour fields, the same as min_color in euler.F
  const Real min_color = enzo::chem::passive_scalar_floor(static_cast<Real>(tiny_number));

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

    int DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num, B3Num;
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

    // Step 2: Loop over active axes, validate face extents, wrap SUBling indices, and
    // route parent-boundary faces to BoundaryFluxesThisTimeStep.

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
              ENZO_FAIL("InitialFluxes & RefinedFluxes are different.\n");
            }
          /* Error check Fluxes to make sure they all exist.
             With lazy FluxHostSlab allocation on GPU, device-only flux slabs
             leave LeftFluxes/RightFluxes NULL while FluxDeviceSlab holds the
             authoritative data. */
          if (use_gpu_flux) {
            if (InitialFluxes->FluxDeviceSlab == nullptr ||
                RefinedFluxes->FluxDeviceSlab == nullptr ||
                InitialFluxes->FluxNumFields < NumberOfBaryonFields ||
                RefinedFluxes->FluxNumFields < NumberOfBaryonFields) {
              enzo::print(stderr, "Some Flux data is not present.\n");
              return FAIL;
            }
          } else {
            for (field = 0; field < NumberOfBaryonFields; field++)
              if ((InitialFluxes->LeftFluxes[field][dim] == NULL) ||
                  (RefinedFluxes->LeftFluxes[field][dim] == NULL) ||
                  (InitialFluxes->RightFluxes[field][dim] == NULL) ||
                  (RefinedFluxes->RightFluxes[field][dim] == NULL)) {
                enzo::print(stderr, "Some Flux data is not present.\n");
                return FAIL;
              }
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

          // Step 3: Build an ordered field list for applying flux corrections.
          std::vector<int> fieldNumberList;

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
              if (enzo::chem::is_passive_mass_scalar(FieldType[field])) {
                fieldNumberList.push_back(field);
              }
            }
          }

          // Step 4 (GPU path): Append remaining advected fields, excluding non-interpolated,
          // conserved, passive-scalar, chemistry (>= ElectronDensity), and diagnostic fields.
          if (use_gpu_flux) {
            for (field = 0; field < NumberOfBaryonFields; field++) {
              if (FieldTypeNoInterpolate(FieldType[field]) == FALSE &&
                  FieldType[field] != Density && FieldType[field] != TotalEnergy &&
                  FieldType[field] != InternalEnergy &&
                  !enzo::chem::is_passive_mass_scalar(FieldType[field]) &&
                  FieldType[field] < ElectronDensity && FieldType[field] != DrivingField1 &&
                  FieldType[field] != DrivingField2 && FieldType[field] != DrivingField3 &&
                  FieldType[field] != GravPotential && FieldType[field] != DebugField) {
                fieldNumberList.push_back(field);
              }
            }

            // Pack flat integer masks into FluxCorrectMeta so the target kernel avoids
            // host field-type helpers and pointer indirections.
            FluxCorrectMeta h_meta{};
            h_meta.nfields = NumberOfBaryonFields;
            // Populate flat integer masks so device tile kernels avoid host field-type helpers.
            h_meta.nlist = static_cast<int>(fieldNumberList.size());
            for (int fi = 0; fi < h_meta.nlist; ++fi) {
              const int fld = fieldNumberList[static_cast<std::size_t>(fi)];
              h_meta.list[fi] = fld;
              h_meta.is_color_density[fi] =
                  (FieldTypeIsDensity(FieldType[fld]) == TRUE && FieldType[fld] != Density) ? 1 : 0;
              h_meta.is_pos_check[fi] =
                  (FieldType[fld] == Density || FieldType[fld] == TotalEnergy ||
                   FieldType[fld] == InternalEnergy)
                      ? 1
                      : 0;
            }
            for (int f = 0; f < NumberOfBaryonFields; ++f) {
              h_meta.is_cons_scale[f] =
                  (HydroMethod != Zeus_Hydro &&
                   (RadiativeCooling == 0 ||
                    (FieldType[f] != TotalEnergy && FieldType[f] != InternalEnergy)) &&
                   MakeFieldConservative(FieldType[f]))
                      ? 1
                      : 0;
              h_meta.is_species_scale[f] =
                  (FluxCorrection == 1 && enzo::chem::is_passive_mass_scalar(FieldType[f]) &&
                   FieldTypeNoInterpolate(FieldType[f]) == FALSE &&
                   FieldTypeIsRadiation(FieldType[f]) == FALSE)
                      ? 1
                      : 0;
            }

            // Compute flattened face counts and stage FluxCorrectMeta onto the device pool
            // when unified memory is disabled.
            const int nx = End[0] - Start[0] + 1;
            const int ny = End[1] - Start[1] + 1;
            const int nz = End[2] - Start[2] + 1;
            const int nface = nx * ny * nz;
            const int nplane = nx * ny;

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
            const int init_nf = InitialFluxes->FluxNumFields;
            const std::size_t ref_dim_off = RefinedFluxes->FluxDimOffset[dim];
            const std::size_t ref_face = static_cast<std::size_t>(RefinedFluxes->FluxFaceSize[dim]);
            const int ref_nf = RefinedFluxes->FluxNumFields;

            // Scalarize slab strides and offsets before launch to avoid capturing host
            // arrays or `this` inside the GPU target lambda.
            const int dim0 = Dim[0];
            const int dim1 = Dim[1];
            const int rdim0 = RefinedDim[0];
            const int rdim1 = RefinedDim[1];
            const int ioff0 = InitialOffset[0];
            const int ioff1 = InitialOffset[1];
            const int ioff2 = InitialOffset[2];
            const int roff0 = RefinedOffset[0];
            const int roff1 = RefinedOffset[1];
            const int roff2 = RefinedOffset[2];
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
              const int bf_nf = BoundaryFluxesThisTimeStep->FluxNumFields;
              const int s0 = Start[0];
              const int s1 = Start[1];
              const int s2 = Start[2];
              const int gfs0 = GridFluxStartIndex[0];
              const int gfs1 = GridFluxStartIndex[1];
              const int gfs2 = GridFluxStartIndex[2];
              const int gfd0 = GridFluxDim[0];
              const int gfd1 = GridFluxDim[1];
              const bool do_lbf = (CorrectLeftBoundaryFlux != 0);
              const bool do_rbf = (CorrectRightBoundaryFlux != 0);
              const int nlist = h_meta.nlist;
              const int nbf_work = nlist * nface;
              // Map tid -> (fi, kk, jj, ii) between refined slab (ioff/dim) and parent
              // boundary slab (gfs/gfd) using linear face indexing.
              enzo::exec::parallel_for_1d(nbf_work, pol, [=](int tid) {
                const int fi = tid / nface;
                const int fpos = tid - fi * nface;
                const int kk = fpos / nplane;
                const int rem = fpos - kk * nplane;
                const int jj = rem / nx;
                const int ii = rem - jj * nx;
                const int fld = d_meta->list[fi];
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

            // Scalarize grid metadata and field indices so the cell kernel captures only
            // device slab pointers and POD values.
            if ((CorrectLeftBaryonField || CorrectRightBaryonField) && d_init != nullptr &&
                d_ref != nullptr && nface > 0) {
              Real *d_slab = this->GetDeviceBaryonSlab();
              const int fstride = this->GetBaryonFieldStride();
              const int gd0 = GridDimension[0];
              const int gd1 = GridDimension[1];
              const int s0 = Start[0];
              const int s1 = Start[1];
              const int s2 = Start[2];
              const int off = Offset;
              const bool do_left = (CorrectLeftBaryonField != 0);
              const bool do_right = (CorrectRightBaryonField != 0);
              const bool dual_e = (DualEnergyFormalism == TRUE);
              const bool use_mhd = (enzo::hydro::is_mhd(HydroMethod) != 0);
              const int rank = GridRank;
              const int dens_f = DensNum;
              const int ge_f = GENum;
              const int te_f = TENum;
              const int v1_f = Vel1Num;
              const int v2_f = Vel2Num;
              const int v3_f = Vel3Num;
              const int b1_f = B1Num;
              const int b2_f = B2Num;
              const int b3_f = B3Num;
              const Real tiny_v = static_cast<Real>(tiny_number);
              const Real min_col = min_color;

              // Assign one thread per left/right face cell pair (idx_l, idx_r) so distinct
              // threads never race on the same BaryonField cell.
              enzo::exec::parallel_for_1d(nface, pol, [=](int fpos) {
                const int kk = fpos / nplane;
                const int rem = fpos - kk * nplane;
                const int jj = rem / nx;
                const int ii = rem - jj * nx;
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

                // Snapshot pre-correction densities; scale conserved fields by rho0 and
                // FluxCorrection == 1 passive scalars to mass fractions before refluxing.
                const int nf_tot = d_meta->nfields;
                const int nlist = d_meta->nlist;
                const Real rho_l0 = d_slab[static_cast<std::size_t>(dens_f) * fstride + idx_l];
                const Real rho_r0 = d_slab[static_cast<std::size_t>(dens_f) * fstride + idx_r];

                for (int f = 0; f < nf_tot; ++f) {
                  Real *fp = d_slab + static_cast<std::size_t>(f) * fstride;
                  if (d_meta->is_cons_scale[f]) {
                    if (do_left)
                      fp[idx_l] *= rho_l0;
                    if (do_right)
                      fp[idx_r] *= rho_r0;
                  }
                  if (d_meta->is_species_scale[f]) {
                    if (do_left)
                      fp[idx_l] /= rho_l0;
                    if (do_right)
                      fp[idx_r] /= rho_r0;
                  }
                }

                // Apply flux deltas: SUBling flips sign and swaps ref_l/ref_r because
                // InitialFluxes belongs to this grid rather than the neighbor.
                bool undo_left = false;
                bool undo_right = false;
                for (int fi = 0; fi < nlist; ++fi) {
                  const int fld = d_meta->list[fi];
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

                  // Floor color densities individually to min_col; on non-positive gas density
                  // or energy, roll back applied fields 0..fi and latch undo_left.
                  if (do_left && !undo_left) {
                    fp[idx_l] += dl;
                    if (d_meta->is_color_density[fi] && fp[idx_l] <= Real(0.0)) {
                      fp[idx_l] = min_col;
                    } else if (d_meta->is_pos_check[fi] && fp[idx_l] <= Real(0.0)) {
                      for (int u = 0; u <= fi; ++u) {
                        const int ufld = d_meta->list[u];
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
                  // Mirror update and 0..fi rollback on idx_r using init_r and u_dr.
                  if (do_right && !undo_right) {
                    fp[idx_r] += dr;
                    if (d_meta->is_color_density[fi] && fp[idx_r] <= Real(0.0)) {
                      fp[idx_r] = min_col;
                    } else if (d_meta->is_pos_check[fi] && fp[idx_r] <= Real(0.0)) {
                      for (int u = 0; u <= fi; ++u) {
                        const int ufld = d_meta->list[u];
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

                // Convert conserved fields back from density-weighted form using updated
                // densities rho_l1/rho_r1 (unchanged for rolled-back cell sides).
                const Real rho_l1 = d_slab[static_cast<std::size_t>(dens_f) * fstride + idx_l];
                const Real rho_r1 = d_slab[static_cast<std::size_t>(dens_f) * fstride + idx_r];

                for (int f = 0; f < nf_tot; ++f) {
                  Real *fp = d_slab + static_cast<std::size_t>(f) * fstride;
                  if (d_meta->is_cons_scale[f]) {
                    if (do_left)
                      fp[idx_l] /= rho_l1;
                    if (do_right)
                      fp[idx_r] /= rho_r1;
                  }
                }

                // Enforce GasEnergy >= tiny_v and reconstruct TotalEnergy from internal,
                // kinetic, and optional MHD magnetic energy for dual-energy consistency.
                if (dual_e) {
                  for (int side = 0; side < 2; ++side) {
                    if ((side == 0 && !do_left) || (side == 1 && !do_right)) {
                      continue;
                    }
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

                // Rescale FluxCorrection == 1 passive scalars back to partial densities.
                for (int f = 0; f < nf_tot; ++f) {
                  if (d_meta->is_species_scale[f]) {
                    Real *fp = d_slab + static_cast<std::size_t>(f) * fstride;
                    if (do_left)
                      fp[idx_l] *= rho_l1;
                    if (do_right)
                      fp[idx_r] *= rho_r1;
                  }
                }
              });
            }

            if (!enzo::target::unified_memory_compiled()) {
              enzo::device_pool::free_device_slab(d_meta, sizeof(FluxCorrectMeta));
            }
            // Step 4 (CPU path): Pre-scale, reflux Cartesian/cylindrical faces, and restore
            // conservative, dual-energy, and species fields.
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
                if (enzo::chem::is_passive_mass_scalar(FieldType[field]) &&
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

                    if (enzo::hydro::is_mhd(HydroMethod)) {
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
                if (enzo::chem::is_passive_mass_scalar(FieldType[field]) &&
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
      // Step 5: Delete RefinedFluxes buffers for legacy non-slab allocations only;
      // slab-backed fluxes are reused across subgrids and freed via DeleteFluxes.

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

// Purpose: Level-batched GPU implementation of conservative AMR refluxing that replaces
// per-pair grid::CorrectForRefinedFluxes calls in UpdateFromFinerGrids for Cartesian grids.
// Returns false on any precondition failure so the caller falls back cleanly to the host path.
//
// Physics & Discretization:
//   Projects child BoundaryFluxes directly on device via ufg_project_flux (summing rx*ry*rz
//   fine sub-cells times dArea = 1 / prod(rf)) rather than materializing intermediate
//   projected RefinedFluxes slabs. Applies the same Berger-Colella refluxing update
//   sgn * (init_v - ref_v), with sgn = +1 when (side == 0) != is_subling and ref_side
//   swapped (1 - side) for SUBling pairs. Field ordering, conservative rho scaling,
//   FluxCorrection == 1 mass-fraction scaling, min_color flooring, 0..fi positivity rollback,
//   and DualEnergyFormalism total-energy restoration match the single-grid GPU path. Fluxes
//   are area- and timestep-integrated in code units.
//
// Algorithm:
//   Step 1: Check global GPU/hydro/Cartesian preconditions, gather local parent-child and
//           SUBling pairs sharing a uniform (rank, nbf, FieldType) layout, and verify valid
//           child BoundaryFluxes device slabs.
//   Step 2: Ensure device residency for participating parent and flux slabs, then build one
//           shared FluxCorrectMeta lookup table for the entire level.
//   Step 3: Construct UfgBfTask boundary-flux tasks and 12 bucketed UfgCellTask entries
//           ((is_subling ? 6 : 0) + dim*2 + side) with exact inclusive 3D parent target boxes.
//   Step 4: Coalesce disjoint tasks into minimal order-preserving, race-free GPU waves (or
//           keep O(N) 12-bucket order when max_ct_per_parent > 128), compute kUfgTile = 64
//           tile prefix offsets, and upload everything in one StagingPack H2D transfer.
//   Step 5: Execute Pass 0 (BoundaryFluxesThisTimeStep) and the coalesced BaryonField waves,
//           then mark RT/H2I dissociation fields dirty under TRANSFER.
//
// Residency & Invariants:
//   Processes only local pairs (ProcessorNumber == MyProcessorNumber) with zero MPI
//   collectives. Every wave is strictly write-race-free because overlapping target boxes on
//   the same parent are placed in strictly increasing wave order matching bucket order 0..11.
bool enzo::level::LevelPipeline::UpdateFromFinerGridsFluxLevelDevice(
    HierarchyEntry *Grids[], const int *local_flux_grids, int nloc_flux, int NumberOfSubgrids[],
    fluxes **SubgridFluxesEstimate[], LevelHierarchyEntry *SUBlingList[], TopGridData *MetaData) {
  if (!enzo::target::gpu_active() || !enzo::hydro::is_active(HydroMethod) ||
      Coordinate != Cartesian) {
    return false;
  }
  if (nloc_flux <= 0) {
    return true;
  }

  // Step 1: Gather local parent-child and SUBling pairs with uniform field metadata.
  struct PairEntry {
    grid *parent;
    grid *child;
    fluxes *init_flux;
    fluxes *bf_flux;
    int parent_idx;
    bool is_subling;
  };

  std::vector<PairEntry> pairs;
  pairs.reserve(static_cast<std::size_t>(nloc_flux) * 4u);
  std::vector<grid *> touched_parents;
  touched_parents.reserve(static_cast<std::size_t>(nloc_flux));

  int ref_rank = -1;
  int ref_nbf = -1;
  int ref_ft[MAX_NUMBER_OF_BARYON_FIELDS];
  int DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
  int B1Num = 0, B2Num = 0, B3Num = 0;

  for (int idx = 0; idx < nloc_flux; ++idx) {
    const int g1 = local_flux_grids[idx];
    grid *parent = Grids[g1]->GridData;
    if (parent == nullptr || parent->ProcessorNumber != MyProcessorNumber) {
      continue;
    }
    if (parent->NumberOfBaryonFields <= 0) {
      continue;
    }
    // Enforce a uniform (GridRank, NumberOfBaryonFields, FieldType) layout across parents
    // so one shared FluxCorrectMeta table serves all kernels on this level.
    if (ref_nbf < 0) {
      ref_rank = parent->GridRank;
      ref_nbf = parent->NumberOfBaryonFields;
      for (int f = 0; f < ref_nbf; ++f) {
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
      for (int f = 0; f < ref_nbf; ++f) {
        if (parent->FieldType[f] != ref_ft[f]) {
          return false;
        }
      }
    }

    // Pair proper child subgrids with parent SubgridFluxesEstimate[g1][loc_sub] and the
    // trailing parent boundary-flux slot bf_flux.
    const int bf_slot = NumberOfSubgrids[g1] - 1;
    fluxes *bf_flux = (bf_slot >= 0) ? SubgridFluxesEstimate[g1][bf_slot] : nullptr;
    const int cur_parent_idx = static_cast<int>(touched_parents.size());
    bool parent_has_pair = false;

    HierarchyEntry *LocNextGrid = Grids[g1]->NextGridNextLevel;
    int loc_sub = 0;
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
          pairs.push_back({parent, child, init_f, bf_flux, cur_parent_idx, false});
          parent_has_pair = true;
        }
      }
      LocNextGrid = LocNextGrid->NextGridThisLevel;
      loc_sub++;
    }

    // Pair non-parented SUBling siblings using parent bf_flux as InitialFluxes.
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
            pairs.push_back({parent, child, bf_flux, bf_flux, cur_parent_idx, true});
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

  // Step 2: Ensure device residency for all participating parents, children, and flux slabs.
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

  // Step 2 (continued): Build shared FluxCorrectMeta once for the entire level; order
  // Density, uncooled energies, optional FluxCorrection == 2 scalars, then advected fields.
  FluxCorrectMeta h_meta{};
  h_meta.nfields = ref_nbf;
  std::vector<int> fieldNumberList;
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
    for (int f = 0; f < ref_nbf; ++f) {
      if (enzo::chem::is_passive_mass_scalar(ref_ft[f])) {
        fieldNumberList.push_back(f);
      }
    }
  }
  for (int f = 0; f < ref_nbf; ++f) {
    if (FieldTypeNoInterpolate(ref_ft[f]) == FALSE && ref_ft[f] != Density &&
        ref_ft[f] != TotalEnergy && ref_ft[f] != InternalEnergy && ref_ft[f] < ElectronDensity &&
        ref_ft[f] != DrivingField1 && ref_ft[f] != DrivingField2 && ref_ft[f] != DrivingField3 &&
        ref_ft[f] != GravPotential && ref_ft[f] != DebugField) {
      fieldNumberList.push_back(f);
    }
  }
  // Populate flat integer masks so device tile kernels avoid host field-type helpers.
  h_meta.nlist = static_cast<int>(fieldNumberList.size());
  for (int fi = 0; fi < h_meta.nlist; ++fi) {
    const int fld = fieldNumberList[static_cast<std::size_t>(fi)];
    h_meta.list[fi] = fld;
    h_meta.is_color_density[fi] =
        (FieldTypeIsDensity(ref_ft[fld]) == TRUE && ref_ft[fld] != Density) ? 1 : 0;
    h_meta.is_pos_check[fi] =
        (ref_ft[fld] == Density || ref_ft[fld] == TotalEnergy || ref_ft[fld] == InternalEnergy) ? 1
                                                                                                : 0;
  }
  for (int f = 0; f < ref_nbf; ++f) {
    h_meta.is_cons_scale[f] =
        (HydroMethod != Zeus_Hydro &&
         (RadiativeCooling == 0 || (ref_ft[f] != TotalEnergy && ref_ft[f] != InternalEnergy)) &&
         MakeFieldConservative(ref_ft[f]))
            ? 1
            : 0;
    h_meta.is_species_scale[f] =
        (FluxCorrection == 1 && enzo::chem::is_passive_mass_scalar(ref_ft[f]) &&
         FieldTypeNoInterpolate(ref_ft[f]) == FALSE && FieldTypeIsRadiation(ref_ft[f]) == FALSE)
            ? 1
            : 0;
  }

  // Step 3: Collect boundary-flux tasks and 12 race-free baryon-correction buckets:
  // bucket = (is_subling ? 6 : 0) + dim * 2 + side, tracking exact 3D target boxes
  // so disjoint buckets can be coalesced into minimal order-preserving GPU waves.
  struct UfgBox3D {
    int x0, x1, y0, y1, z0, z1;
  };
  struct UfgCellEntry {
    UfgCellTask task;
    UfgBox3D box;
    int parent_idx;
  };
  std::vector<UfgBfTask> h_bf_tasks;
  std::vector<UfgCellEntry> h_buckets[12];
  h_bf_tasks.reserve(pairs.size() * 2u);
  for (int b = 0; b < 12; ++b) {
    h_buckets[b].reserve(pairs.size());
  }

  // Compute per-pair refinement factors rf[] and fine-to-coarse weight dArea = 1 / prod(rf).
  for (const PairEntry &pe : pairs) {
    grid *parent = pe.parent;
    grid *child = pe.child;
    fluxes *InitialFluxes = pe.init_flux;
    fluxes *BoundaryFluxesThisTimeStep = pe.bf_flux;
    const bool is_subling = pe.is_subling;

    int rf[MAX_DIMENSION] = {1, 1, 1};
    parent->ComputeRefinementFactors(child, rf);
    for (int i = ref_rank; i < MAX_DIMENSION; ++i) {
      rf[i] = 1;
    }
    const int total_ref = rf[0] * rf[1] * rf[2];
    const Real dArea = Real(1.0) / static_cast<Real>(total_ref);

    for (int dim = 0; dim < ref_rank; ++dim) {
      if (parent->GridDimension[dim] <= 1 || child->GridDimension[dim] <= 1) {
        continue;
      }

      // Project child global flux bounds to the parent level via integer division by rf[]
      // and verify exact extent agreement for proper subgrids.
      int child_dims[3] = {1, 1, 1};
      std::int64_t ref_lstart[3] = {0, 0, 0}, ref_lend[3] = {0, 0, 0};
      std::int64_t ref_rstart[3] = {0, 0, 0}, ref_rend[3] = {0, 0, 0};
      for (int i = 0; i < ref_rank; ++i) {
        child_dims[i] =
            static_cast<int>(child->BoundaryFluxes->LeftFluxEndGlobalIndex[dim][i] -
                             child->BoundaryFluxes->LeftFluxStartGlobalIndex[dim][i] + 1);
        ref_lstart[i] = child->BoundaryFluxes->LeftFluxStartGlobalIndex[dim][i] / rf[i];
        ref_lend[i] = child->BoundaryFluxes->LeftFluxEndGlobalIndex[dim][i] / rf[i];
        ref_rstart[i] = child->BoundaryFluxes->RightFluxStartGlobalIndex[dim][i] / rf[i];
        ref_rend[i] = child->BoundaryFluxes->RightFluxEndGlobalIndex[dim][i] / rf[i];
      }

      if (!is_subling) {
        for (int j = 0; j < ref_rank; ++j) {
          if (InitialFluxes->LeftFluxStartGlobalIndex[dim][j] != ref_lstart[j] ||
              InitialFluxes->LeftFluxEndGlobalIndex[dim][j] != ref_lend[j]) {
            ENZO_FAIL("InitialFluxes & RefinedFluxes are different (GPU UFG batch).\n");
          }
        }
      }

      bool corr_left_b = true;
      bool corr_right_b = true;
      int ref_off[3] = {0, 0, 0};
      int init_off[3] = {0, 0, 0};

      // Wrap SUBling global indices across periodic domain boundaries, pick the contacting
      // face, and compute refined-slab offset ref_off.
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
        for (int i = 0; i < ref_rank; ++i) {
          ref_off[i] = static_cast<int>(enzo::max<std::int64_t>(
              InitialFluxes->LeftFluxStartGlobalIndex[dim][i] - ref_lstart[i], 0));
        }
        ref_lstart[dim] = 0;
        ref_off[dim] = 0;
      }

      if (!corr_left_b && !corr_right_b) {
        continue;
      }

      // Convert global bounds to parent-local indices and compute the right-face Offset (+2).
      int Start[3] = {0, 0, 0};
      int End[3] = {0, 0, 0};
      for (int i = 0; i < ref_rank; ++i) {
        const std::int64_t grid_off = enzo::nint<std::int64_t>(
            (parent->CellLeftEdge[i][0] - DomainLeftEdge[i]) / parent->CellWidth[i][0]);
        Start[i] = static_cast<int>(
            enzo::max(InitialFluxes->LeftFluxStartGlobalIndex[dim][i], ref_lstart[i]) - grid_off);
        End[i] = static_cast<int>(
            enzo::min(InitialFluxes->LeftFluxEndGlobalIndex[dim][i], ref_lend[i]) - grid_off);
      }
      Start[dim] = enzo::max(Start[dim] - 1, 0);
      End[dim] = Start[dim];

      int Dim[3] = {End[0] - Start[0] + 1, End[1] - Start[1] + 1, End[2] - Start[2] + 1};
      int Offset = static_cast<int>(InitialFluxes->RightFluxStartGlobalIndex[dim][dim] -
                                    InitialFluxes->LeftFluxStartGlobalIndex[dim][dim] + 2);
      Offset = enzo::min(Offset, parent->GridDimension[dim] - 1);

      // SUBling targets the parent inner face (Offset - 2) using active tangential extent.
      if (is_subling) {
        Offset -= 2;
        Start[dim]++;
        End[dim]++;
        for (int i = 0; i < ref_rank; ++i) {
          if (i != dim) {
            Dim[i] = parent->GridEndIndex[i] - parent->GridStartIndex[i] + 1;
            init_off[i] = static_cast<int>(enzo::max<std::int64_t>(
                ref_lstart[i] - InitialFluxes->LeftFluxStartGlobalIndex[dim][i], 0));
          } else {
            Dim[i] = 1;
            init_off[i] = 0;
          }
        }
      }

      // Route faces on parent boundaries to BoundaryFluxes instead of BaryonField.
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

      const int nx = End[0] - Start[0] + 1;
      const int ny = End[1] - Start[1] + 1;
      const int nz = End[2] - Start[2] + 1;
      if (nx <= 0 || ny <= 0 || nz <= 0) {
        continue;
      }

      // Force normal-axis ratio to 1 so ufg_project_flux sums only the tangential sub-face.
      const int rx = (dim == 0) ? 1 : rf[0];
      const int ry = (dim == 1) ? 1 : rf[1];
      const int rz = (dim == 2) ? 1 : rf[2];

      // Queue boundary-flux overwrite tasks projecting directly from child device flux slabs.
      if ((corr_left_bf || corr_right_bf) && CorrectParentBoundaryFlux &&
          BoundaryFluxesThisTimeStep != nullptr &&
          BoundaryFluxesThisTimeStep->FluxDeviceSlab != nullptr && h_meta.nlist > 0) {
        int gfs[3] = {parent->GridStartIndex[0], parent->GridStartIndex[1],
                      parent->GridStartIndex[2]};
        int gfd[3] = {parent->GridEndIndex[0] - parent->GridStartIndex[0] + 1,
                      parent->GridEndIndex[1] - parent->GridStartIndex[1] + 1,
                      parent->GridEndIndex[2] - parent->GridStartIndex[2] + 1};
        gfs[dim] = Start[dim];
        gfd[dim] = 1;
        auto push_bf = [&](int side) {
          UfgBfTask bt{};
          bt.d_bf = BoundaryFluxesThisTimeStep->FluxDeviceSlab;
          bt.d_child_flux = child->BoundaryFluxes->FluxDeviceSlab;
          bt.bf_dim_off = BoundaryFluxesThisTimeStep->FluxDimOffset[dim];
          bt.bf_face = static_cast<std::size_t>(BoundaryFluxesThisTimeStep->FluxFaceSize[dim]);
          bt.src_dim_off = child->BoundaryFluxes->FluxDimOffset[dim];
          bt.src_face = static_cast<std::size_t>(child->BoundaryFluxes->FluxFaceSize[dim]);
          bt.bf_nf = BoundaryFluxesThisTimeStep->FluxNumFields;
          bt.src_nf = child->BoundaryFluxes->FluxNumFields;
          // Source face strides (d0, d1) and tangential ratios (rx, ry, rz) drive
          // fine-to-coarse flux averaging into parent destination (s0..s2 minus gfs0..gfs2).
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

      // Convert axial Offset to a flat cell stride and bucket UfgCellTask entries by
      // (is_subling ? 6 : 0) + dim * 2 + side for race-free scheduling.
      if (corr_left_b || corr_right_b) {
        int cell_offset = Offset;
        for (int i = 0; i < dim; ++i) {
          cell_offset *= parent->GridDimension[i];
        }
        auto push_cell = [&](int side) {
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
          // ioff indexes parent InitialFluxes while roff indexes neighbor RefinedFluxes
          // for SUBling faces; box (sx..sz) tracks the inclusive 3D target for wave packing.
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
          const int sx = Start[0] + ((side == 1 && dim == 0) ? Offset : 0);
          const int sy = Start[1] + ((side == 1 && dim == 1) ? Offset : 0);
          const int sz = Start[2] + ((side == 1 && dim == 2) ? Offset : 0);
          const UfgBox3D box{sx, sx + nx - 1, sy, sy + ny - 1, sz, sz + nz - 1};
          const int b = (is_subling ? 6 : 0) + dim * 2 + side;
          h_buckets[b].push_back(UfgCellEntry{ct, box, pe.parent_idx});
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

  // Step 4: Count tasks per parent to choose wave coalescing vs. O(N) 12-bucket order.
  std::size_t total_ct = 0;
  std::size_t max_ct_per_parent = 0;
  const std::size_t n_touched_parents = touched_parents.size();
  {
    std::vector<std::size_t> parent_counts(n_touched_parents, 0u);
    for (int b = 0; b < 12; ++b) {
      total_ct += h_buckets[b].size();
      for (const UfgCellEntry &ent : h_buckets[b]) {
        const std::size_t c = ++parent_counts[static_cast<std::size_t>(ent.parent_idx)];
        if (c > max_ct_per_parent) {
          max_ct_per_parent = c;
        }
      }
    }
  }
  std::vector<std::vector<UfgCellTask>> h_waves;
  if (max_ct_per_parent <= 128u) {
    /* Coalesce the 12 buckets into minimal order-preserving, strictly race-free GPU waves:
       any two tasks touching different parents OR disjoint 3D target cell boxes share a wave,
       while any overlapping tasks execute in strictly increasing wave order matching b = 0..11. */
    std::vector<std::vector<std::pair<int, UfgBox3D>>> parent_placed(n_touched_parents);
    for (int b = 0; b < 12; ++b) {
      for (const UfgCellEntry &ent : h_buckets[b]) {
        auto &placed = parent_placed[static_cast<std::size_t>(ent.parent_idx)];
        int max_conflict_w = -1;
        for (const auto &pw : placed) {
          if (pw.first <= max_conflict_w) {
            continue;
          }
          const UfgBox3D &ob = pw.second;
          if (!(ent.box.x1 < ob.x0 || ob.x1 < ent.box.x0 || ent.box.y1 < ob.y0 ||
                ob.y1 < ent.box.y0 || ent.box.z1 < ob.z0 || ob.z1 < ent.box.z0)) {
            max_conflict_w = pw.first;
          }
        }
        const int w = max_conflict_w + 1;
        if (static_cast<std::size_t>(w) >= h_waves.size()) {
          h_waves.resize(static_cast<std::size_t>(w + 1));
        }
        h_waves[static_cast<std::size_t>(w)].push_back(ent.task);
        placed.emplace_back(w, ent.box);
      }
    }
  } else {
    /* Large coarse levels (e.g. L0 with thousands of subgrids): keep O(N) 12-bucket layout. */
    h_waves.reserve(12);
    for (int b = 0; b < 12; ++b) {
      if (h_buckets[b].empty()) {
        continue;
      }
      h_waves.emplace_back();
      auto &wv = h_waves.back();
      wv.reserve(h_buckets[b].size());
      for (const UfgCellEntry &ent : h_buckets[b]) {
        wv.push_back(ent.task);
      }
    }
  }

  // Build CSR-style tile prefix offsets (kUfgTile = 64 cells per tile) per wave so each
  // wave executes in a single for_each_tile_offsets_batch launch.
  constexpr std::int32_t kUfgTile = 64;
  const std::size_t n_waves = h_waves.size();
  std::vector<UfgCellTask> h_cell_tasks;
  h_cell_tasks.reserve(total_ct);
  std::vector<std::int32_t> h_cell_toffs;
  h_cell_toffs.reserve(total_ct + n_waves);

  std::vector<int> wave_t_beg(n_waves, 0);
  std::vector<int> wave_t_end(n_waves, 0);
  std::vector<std::size_t> wave_off_beg(n_waves, 0);
  std::vector<std::int32_t> wave_tiles(n_waves, 0);
  std::int64_t total_cell_tiles = 0;
  for (std::size_t w = 0; w < n_waves; ++w) {
    wave_t_beg[w] = static_cast<int>(h_cell_tasks.size());
    wave_off_beg[w] = h_cell_toffs.size();
    std::int32_t b_tiles = 0;
    h_cell_toffs.push_back(0);
    for (const UfgCellTask &ct : h_waves[w]) {
      h_cell_tasks.push_back(ct);
      const std::int32_t nwork = ct.nx * ct.ny * ct.nz;
      b_tiles += (nwork + kUfgTile - 1) / kUfgTile;
      h_cell_toffs.push_back(b_tiles);
    }
    wave_t_end[w] = static_cast<int>(h_cell_tasks.size());
    wave_tiles[w] = b_tiles;
    total_cell_tiles += b_tiles;
  }

  // Build matching tile prefix offsets for Pass 0 boundary-flux overwrite tasks.
  std::vector<std::int32_t> h_bf_toffs;
  h_bf_toffs.reserve(h_bf_tasks.size() + 1u);
  h_bf_toffs.push_back(0);
  std::int32_t total_bf_tiles = 0;
  for (const UfgBfTask &bt : h_bf_tasks) {
    const std::int32_t nwork = bt.nx * bt.ny * bt.nz;
    total_bf_tiles += (nwork + kUfgTile - 1) / kUfgTile;
    h_bf_toffs.push_back(total_bf_tiles);
  }

  if (total_bf_tiles == 0 && total_cell_tiles == 0) {
#ifdef TRANSFER
    for (grid *parent : touched_parents) {
      parent->MarkRTFieldsDirty();
      parent->MarkKdissH2IDirty();
    }
#endif
    return true;
  }

  /* Pack FluxCorrectMeta + bf tasks/offs + cell tasks/offs into 1 device slab + 1 H2D */
  enzo::staging::StagingPack pack;
  const auto s_meta = pack.reserve<FluxCorrectMeta>(1);
  const auto s_bft = pack.reserve<UfgBfTask>(h_bf_tasks);
  const auto s_bfo = pack.reserve<std::int32_t>(h_bf_toffs);
  const auto s_ct = pack.reserve<UfgCellTask>(h_cell_tasks);
  const auto s_co = pack.reserve<std::int32_t>(h_cell_toffs);
  pack.allocate();
  pack.copy_in_scalar(s_meta, h_meta);
  pack.copy_in(s_bft, h_bf_tasks);
  pack.copy_in(s_bfo, h_bf_toffs);
  pack.copy_in(s_ct, h_cell_tasks);
  pack.copy_in(s_co, h_cell_toffs);
  pack.upload(0, enzo::target::FieldGroupIndex::kCount);

  const FluxCorrectMeta *d_meta = pack.device_ptr(s_meta);
  const UfgBfTask *d_bft = pack.device_ptr(s_bft);
  const std::int32_t *d_bfo = pack.device_ptr(s_bfo);
  const UfgCellTask *d_ct = pack.device_ptr(s_ct);
  const std::int32_t *d_co = pack.device_ptr(s_co);

  // Step 5: Launch Pass 0 batched BoundaryFluxesThisTimeStep projection update.
  if (total_bf_tiles > 0) {
    enzo::batch::for_each_tile_offsets_batch<kUfgTile>(
        d_bfo, h_bf_tasks.size(), total_bf_tiles, [=](std::int32_t ti, std::int32_t fpos) {
          const UfgBfTask &t = d_bft[ti];
          const int nplane = t.nx * t.ny;
          if (fpos >= nplane * t.nz) {
            return;
          }
          const int kk = fpos / nplane;
          const int rem = fpos - kk * nplane;
          const int jj = rem / t.nx;
          const int ii = rem - jj * t.nx;
          const std::size_t gfidx =
              static_cast<std::size_t>((t.s0 + ii - t.gfs0) + (t.s1 + jj - t.gfs1) * t.gfd0 +
                                       (t.s2 + kk - t.gfs2) * t.gfd1 * t.gfd0);
          const int nlist = d_meta->nlist;
          for (int fi = 0; fi < nlist; ++fi) {
            const int fld = d_meta->list[fi];
            const Real ref_val =
                ufg_project_flux(t.d_child_flux, t.src_dim_off, t.src_face, t.src_nf, t.side, fld,
                                 ii, jj, kk, t.d0, t.d1, t.rx, t.ry, t.rz, t.dArea);
            const std::size_t dst_idx =
                t.bf_dim_off + static_cast<std::size_t>(t.side * t.bf_nf + fld) * t.bf_face + gfidx;
            t.d_bf[dst_idx] = ref_val;
          }
        });
  }

  // Step 5 (continued): Run coalesced, race-free BaryonField correction waves (or the
  // O(N) 12-bucket fallback) using scalarized host-side field indices and tolerances.
  const bool dual_e = (DualEnergyFormalism == TRUE);
  const bool use_mhd = (enzo::hydro::is_mhd(HydroMethod) != 0);
  const int rank = ref_rank;
  const int dens_f = DensNum;
  const int ge_f = GENum;
  const int te_f = TENum;
  const int v1_f = Vel1Num;
  const int v2_f = Vel2Num;
  const int v3_f = Vel3Num;
  const int b1_f = B1Num;
  const int b2_f = B2Num;
  const int b3_f = B3Num;
  const Real tiny_v = static_cast<Real>(tiny_number);
  const Real min_col = enzo::chem::passive_scalar_floor(tiny_v);

  // Dispatch one batched kernel launch per wave using slice pointers (d_co_b, d_ct_b).
  for (std::size_t w = 0; w < n_waves; ++w) {
    const std::int32_t ntiles = wave_tiles[w];
    if (ntiles <= 0) {
      continue;
    }
    const std::size_t n_seg = static_cast<std::size_t>(wave_t_end[w] - wave_t_beg[w]);
    const std::int32_t *d_co_b = d_co + wave_off_beg[w];
    const UfgCellTask *d_ct_b = d_ct + wave_t_beg[w];
    enzo::batch::for_each_tile_offsets_batch<kUfgTile>(
        d_co_b, n_seg, ntiles, [=](std::int32_t ti, std::int32_t fpos) {
          const UfgCellTask &t = d_ct_b[ti];
          const int nplane = t.nx * t.ny;
          if (fpos >= nplane * t.nz) {
            return;
          }
          const int kk = fpos / nplane;
          const int rem = fpos - kk * nplane;
          const int jj = rem / t.nx;
          const int ii = rem - jj * t.nx;

          const std::size_t idx_l =
              (static_cast<std::size_t>(t.s2 + kk) * static_cast<std::size_t>(t.gd1) +
               static_cast<std::size_t>(t.s1 + jj)) *
                  static_cast<std::size_t>(t.gd0) +
              static_cast<std::size_t>(t.s0 + ii);
          const std::size_t cidx =
              (t.side == 0) ? idx_l : (idx_l + static_cast<std::size_t>(t.cell_offset));

          // SUBling swaps ref_side (0 <-> 1), indexes refined flux via roff, and flips sgn.
          const std::size_t fidx = static_cast<std::size_t>(
              ((kk + t.ioff2) * t.dim1 + (jj + t.ioff1)) * t.dim0 + (ii + t.ioff0));
          const int pi = (t.is_subling != 0) ? (ii + t.roff0) : (ii + t.ioff0);
          const int pj = (t.is_subling != 0) ? (jj + t.roff1) : (jj + t.ioff1);
          const int pk = (t.is_subling != 0) ? (kk + t.roff2) : (kk + t.ioff2);
          const int init_side = t.side;
          const int ref_side = (t.is_subling != 0) ? (1 - t.side) : t.side;
          const Real sgn = ((t.side == 0) != (t.is_subling != 0)) ? Real(1.0) : Real(-1.0);

          // Snapshot pre-correction rho0; convert conserved fields to density-weighted form
          // and FluxCorrection == 1 passive scalars to mass fractions before refluxing.
          Real *d_slab = t.d_slab;
          const std::size_t fstride = t.fstride;
          const int nf_tot = d_meta->nfields;
          const int nlist = d_meta->nlist;
          const Real rho0 = d_slab[static_cast<std::size_t>(dens_f) * fstride + cidx];

          for (int f = 0; f < nf_tot; ++f) {
            Real *fp = d_slab + static_cast<std::size_t>(f) * fstride;
            if (d_meta->is_cons_scale[f]) {
              fp[cidx] *= rho0;
            }
            if (d_meta->is_species_scale[f]) {
              fp[cidx] /= rho0;
            }
          }

          // Apply sgn * (init_v - ref_v) directly from projected child fluxes; floor color
          // densities to min_col, or roll back 0..fi on non-positive density or energy.
          bool undo = false;
          for (int fi = 0; fi < nlist; ++fi) {
            if (undo) {
              break;
            }
            const int fld = d_meta->list[fi];
            Real *fp = d_slab + static_cast<std::size_t>(fld) * fstride;
            const Real init_v =
                t.d_init[t.init_dim_off +
                         static_cast<std::size_t>(init_side * t.init_nf + fld) * t.init_face +
                         fidx];
            const Real ref_v =
                ufg_project_flux(t.d_child_flux, t.src_dim_off, t.src_face, t.src_nf, ref_side, fld,
                                 pi, pj, pk, t.d0, t.d1, t.rx, t.ry, t.rz, t.dArea);
            fp[cidx] += sgn * (init_v - ref_v);
            if (d_meta->is_color_density[fi] && fp[cidx] <= Real(0.0)) {
              fp[cidx] = min_col;
            } else if (d_meta->is_pos_check[fi] && fp[cidx] <= Real(0.0)) {
              for (int u = 0; u <= fi; ++u) {
                const int ufld = d_meta->list[u];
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

          // Divide conserved fields back by post-correction rho1 (unchanged if rolled back).
          const Real rho1 = d_slab[static_cast<std::size_t>(dens_f) * fstride + cidx];
          for (int f = 0; f < nf_tot; ++f) {
            if (d_meta->is_cons_scale[f]) {
              d_slab[static_cast<std::size_t>(f) * fstride + cidx] /= rho1;
            }
          }

          // Clamp GasEnergy >= tiny_v and restore TotalEnergy from internal, kinetic, and
          // optional MHD magnetic energy so dual-energy faces remain consistent.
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

          // Restore FluxCorrection == 1 passive scalars from mass fractions at rho1.
          for (int f = 0; f < nf_tot; ++f) {
            if (d_meta->is_species_scale[f]) {
              d_slab[static_cast<std::size_t>(f) * fstride + cidx] *= rho1;
            }
          }
        });
  }

#ifdef TRANSFER
  for (grid *parent : touched_parents) {
    parent->MarkRTFieldsDirty();
    parent->MarkKdissH2IDirty();
  }
#endif
  return true;
}
