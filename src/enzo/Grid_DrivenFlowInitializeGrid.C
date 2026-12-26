/***********************************************************************
/
/  GRID CLASS: DrivenFlowInitializeGrid
/
/  written by: Wolfram Schmidt
/  date:       May, 2005
/  modified1:  Sep, 2014: modified to support enzo 2.4 // P. Grete
/
/  PURPOSE: Initializes grid for a driven flow simulation
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include "preincludes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoProblemInitHelpers.h"

// Initializes a uniform, quiescent (v = 0) grid for stochastically driven turbulence
// simulations in code units from DrivenFlowDensity, DrivenFlowPressure, and
// x-directed DrivenFlowMagField. Registers the field schema on all ranks; when
// SetBaryonFields is non-zero on the owning MPI rank (host CPU), allocates arrays
// and populates thermal, optional MHD magnetic (except MHD_Li with EOSType == 3),
// and dual-energy fields.
int grid::DrivenFlowInitializeGrid(Real DrivenFlowDensity, Real DrivenFlowPressure,
                                   Real DrivenFlowMagField, int SetBaryonFields) {
  /* create fields */

  const auto schema = enzo::init::BuildDrivenFlowFieldSchema();
  this->ApplyFieldSchema(schema);
  [[maybe_unused]] const int iden = schema.find_or_zero(Density);
  [[maybe_unused]] const int ietot = schema.find_or_zero(TotalEnergy);
  [[maybe_unused]] const int ieint = schema.find_or_zero(InternalEnergy);
  [[maybe_unused]] const int iBx = schema.find_or_zero(Bfield1);

  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (!SetBaryonFields)
    return SUCCESS;

  int size = 1;

  for (int dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  this->AllocateGrids();

  /* set density, total energy and velocity in problem dimension */

  Real Energy = DrivenFlowPressure / ((Gamma - 1.0) * DrivenFlowDensity);

  for (int i = 0; i < size; i++) {
    BaryonField[iden][i] = DrivenFlowDensity;
    BaryonField[ietot][i] = Energy;
  }

  if (DualEnergyFormalism)  ///CF (internal energy = total energy, because v=0)
    for (int i = 0; i < size; i++) {
      BaryonField[ieint][i] = Energy;
    }
  enzo::print("DrivenFlowInitializeGrid {:f} {:f} {:f} {:f}\n", DrivenFlowDensity,
              DrivenFlowPressure, Gamma, Energy);

  if (HydroMethod == MHD_RK) {
    for (int i = 0; i < size; i++) {
      BaryonField[iBx][i] = DrivenFlowMagField;
    }
    Energy += 0.5 * pow(DrivenFlowMagField, 2) / DrivenFlowDensity;
  }

  if (enzo::hydro::is_mhd_ct(HydroMethod)) {
    for (int i = 0; i < MagneticSize[0]; i++) {
      MagneticField[0][i] = DrivenFlowMagField;
    }
    Energy += 0.5 * pow(DrivenFlowMagField, 2) / DrivenFlowDensity;
    this->CenterMagneticField();
  }

  if (!(HydroMethod == MHD_Li && EOSType == 3))
    for (int i = 0; i < size; i++)
      BaryonField[ietot][i] = Energy;

  return SUCCESS;
}
