/***********************************************************************
/
/  GRID CLASS (COMPUTE THE TEMPERATURE FIELD)
/
/  written by: Greg Bryan
/  date:       April, 1995
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/
************************************************************************/

// Compute the pressure at the requested time.  The pressure here is
//   just the ideal-gas equation-of-state.

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "fortran.def"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "CosmologyParameters.h"

/* function prototypes */

extern "C" void FORTRAN_NAME(calc_tdust_3d)(Real *d, Real *de, Real *HI, Real *HII, Real *HeI,
                                            Real *HeII, Real *HeIII, Real *HM, Real *H2I,
                                            Real *H2II, int *in, int *jn, int *kn, int *nratec,
                                            int *iexpand, int *ispecies, int *idim, int *is,
                                            int *js, int *ks, int *ie, int *je, int *ke, Real *aye,
                                            Real *temstart, Real *temend, Real *gasgra, Real *utem,
                                            Real *uxyz, Real *uaye, Real *urho, Real *utim,
                                            Real *gas_temp, Real *dust_temp);

// Computes cell-centered dust temperature (dust_temperature, in K) over the active grid
// region from gas temperature (in K), density, and primordial MultiSpecies fields via
// Fortran kernel calc_tdust_3d using CoolData.gas_grain tables, unit scales at Time, and
// expansion factor afloat at Time + 0.5*dtFixed. Requires host kBaryons RO and MultiSpecies.
int grid::ComputeDustTemperatureField(Real *temperature, Real *dust_temperature) {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(
      enzo::target::kBaryons,
      enzo::target::AccessMode::kReadOnly); /* Return if not using MultiSpecies chemistry. */
  if (!MultiSpecies) {
    ENZO_FAIL("Dust temperature calculation requires MultiSpecies > 0.\n");
  }

  int DensNum = FindField(Density, FieldType, NumberOfBaryonFields);
  if (DensNum < 0)
    ENZO_FAIL("Cannot find density.");

  enzo::ctx::PhysicsContextOptions opts;
  opts.include_hydro = false;
  opts.require_species = true;
  opts.include_units = true;
  opts.unit_time_policy = enzo::ctx::TimeEvalPolicy::AtGridTime;
  opts.expansion_time_policy = enzo::ctx::TimeEvalPolicy::AtHalfStep;
  auto ctx = this->BuildPhysicsContext(opts);
  Real afloat = ctx.units.afloat();

  /* Call the appropriate FORTRAN routine to do the work. */

  FORTRAN_NAME(calc_tdust_3d)(
      BaryonField[DensNum], BaryonField[ctx.species.De], BaryonField[ctx.species.HI],
      BaryonField[ctx.species.HII], BaryonField[ctx.species.HeI], BaryonField[ctx.species.HeII],
      BaryonField[ctx.species.HeIII], BaryonField[ctx.species.HM], BaryonField[ctx.species.H2I],
      BaryonField[ctx.species.H2II], GridDimension, GridDimension + 1, GridDimension + 2,
      &CoolData.NumberOfTemperatureBins, &ComovingCoordinates, &MultiSpecies, &GridRank,
      GridStartIndex, GridStartIndex + 1, GridStartIndex + 2, GridEndIndex, GridEndIndex + 1,
      GridEndIndex + 2, &afloat, &CoolData.TemperatureStart, &CoolData.TemperatureEnd,
      CoolData.gas_grain, &ctx.units.TemperatureUnits, &ctx.units.LengthUnits, &ctx.units.aUnits,
      &ctx.units.DensityUnits, &ctx.units.TimeUnits, temperature, dust_temperature);

  return SUCCESS;
}
