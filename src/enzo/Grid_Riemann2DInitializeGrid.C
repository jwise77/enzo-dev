/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE 2D FOUR-QUADRANT RIEMANN PROBLEM)
/
/  PURPOSE:
/    Populates a 2D or 3D grid with four constant states around
/    (params.center[0], params.center[1]). Defaults correspond to the
/    four-rarefaction (R-R-R-R) problem (Liska & Wendroff 2003, Case 1
/    description; Lax & Liu 1998, Configuration 2).
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoProblemInitHelpers.h"
#include "Riemann2DParameters.h"

// Initializes a 2D or 3D four-quadrant Riemann problem in code units from
// Riemann2DParameters. Applies the shock-tube field schema on all ranks, then
// allocates grids and populates quadrant states (plus optional shock-tracking
// fields when ShockMethod != 0) on CPU on the owning MPI rank
// (ProcessorNumber == MyProcessorNumber).
int grid::Riemann2DInitializeGrid(const enzo::init::Riemann2DParameters &params) {
  const enzo::init::FieldSchema schema = enzo::init::BuildHydroShockTubesFieldSchema(GridRank);
  this->ApplyFieldSchema(schema);

  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  // Allocate baryon arrays and look up hydro/MHD and optional shock-tracking fields.
  this->AllocateGrids();

  enzo::init::GridHydroMHDFieldIndices hf;
  if (enzo::init::IdentifyGridHydroMHDFields(*this, hf) == FAIL) {
    ENZO_FAIL("Error in IdentifyGridHydroMHDFields.\n");
  }
  const int MachNum = schema.find(Mach);
  const int PSTempNum = schema.find(PreShockTemperature);
  const int PSDenNum = schema.find(PreShockDensity);

  // Precompute ideal-gas specific internal energy for each of the four quadrants.
  Real eint[4];
  for (int q = 0; q < 4; ++q) {
    eint[q] = params.pressure[q] / ((Gamma - Real(1.0)) * params.density[q]);
  }

  // Assign each cell (including ghost zones) to its quadrant around params.center.
  for (int k = 0; k < GridDimension[2]; ++k) {
    for (int j = 0; j < GridDimension[1]; ++j) {
      const FLOAT y = CellLeftEdge[1][j] + FLOAT(0.5) * CellWidth[1][j];
      for (int i = 0; i < GridDimension[0]; ++i) {
        const FLOAT x = CellLeftEdge[0][i] + FLOAT(0.5) * CellWidth[0][i];
        const int q = params.select_quadrant(x, y);
        const int index = GRIDINDEX_NOGHOST(i, j, k);

        enzo::init::WriteCellHydroMHDState(*this, hf, index, params.density[q], eint[q],
                                           params.vel_x[q], params.vel_y[q], Real(0));

        // Seed shock-detection and pre-shock fields with tiny_number when enabled.
        if (ShockMethod != 0) {
          if (MachNum >= 0) {
            BaryonField[MachNum][index] = tiny_number;
          }
          if (StorePreShockFields != 0) {
            if (PSTempNum >= 0) {
              BaryonField[PSTempNum][index] = tiny_number;
            }
            if (PSDenNum >= 0) {
              BaryonField[PSDenNum][index] = tiny_number;
            }
          }
        }
      }
    }
  }

  return SUCCESS;
}
