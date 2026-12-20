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
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "fortran.def"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "EnzoEOS.h"

/* Set the mean molecular mass. */

#define MU_METAL 16.0

/* This is minimum returned temperature. (K) */

#define MINIMUM_TEMPERATURE 1.0

/* function prototypes */

Eint grid::ComputeTemperatureField(Real *temperature, Eint IncludeCRs) {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(
      enzo::target::kBaryons,
      enzo::target::AccessMode::
          kReadOnly); /* If Gadget equilibrium cooling is on, call the appropriate routine,
     then exit - don't use the rest of the routine. */

  if (GadgetEquilibriumCooling) {
    if (this->GadgetComputeTemperature(Time, temperature) == FAIL) {
      if (enzo_omp::in_parallel()) {
        enzo::print(stderr, "Error in grid->ComputePressure: Gadget.\n");
        return FAIL;
      }
      ENZO_FAIL("Error in grid->ComputePressure: Gadget.");
    }
    return SUCCESS;
  }

  /* Compute the pressure first. */

  if (this->ComputePressure(Time, temperature, 0, IncludeCRs) == FAIL) {
    return FAIL;
  }

  const Eint size = this->GetGridSize();

  /* Find Density, if possible. */

  Eint DensNum = FindField(Density, FieldType, NumberOfBaryonFields);
  if (DensNum < 0) {
    if (enzo_omp::in_parallel()) {
      enzo::print(stderr, "Cannot find density.\n");
      return FAIL;
    }
    ENZO_FAIL("Cannot find density.");
  }

  /* Find metal field */

  Eint MetalNum = FindField(Metallicity, FieldType, NumberOfBaryonFields);
  if (MetalNum == -1)
    MetalNum = FindField(SNColour, FieldType, NumberOfBaryonFields);
  const bool MetalFieldPresent = (MetalNum != -1);
  const Real inv_metal_mol = Real(1.0) / Real(MU_METAL);

  if (ProblemType == 60 || ProblemType == 61) {  //AK
    for (Eint i = 0; i < size; i++) {
      if (BaryonField[DensNum][i] <= 0.0)
        temperature[i] = 1.0;
      else
        temperature[i] /= BaryonField[DensNum][i];
    }
    return SUCCESS;
  }

  const auto units = this->BuildUnitContext();
  const Real TemperatureUnits = units.TemperatureUnits;

  /* For Sedov Explosion compute temperature without floor */

  Real mol_weight = Mu, min_temperature = 1.0;  // Mu is now read from parameter file

  // this : would not be needed as we can specify it in parameter file:
  if (ProblemType == 7) {  //AK for Sedov explosion test
    mol_weight = 1.0;
    min_temperature = tiny_number;
  }

  if (ProblemType == 31 &&
      this->_GalaxySimulationInitialization == 1) {  // hardcode mu=0.6 for ICs only
    for (Eint i = 0; i < size; i++)
      temperature[i] =
          enzo::eos::apply_floor(TemperatureUnits * temperature[i] * Real(0.6) /
                                     enzo::eos::apply_floor(BaryonField[DensNum][i], tiny_number),
                                 min_temperature);
    if (debug)
      enzo::print("GalaxySimulation: Overriding mean molecular weight to be 0.6\n");
    return SUCCESS;
  }

  if (MultiSpecies == FALSE)

    /* If the multi-species flag is not set,
       Compute temperature T = p/d and assume mu = Mu (global data). */

    for (Eint i = 0; i < size; i++)
      temperature[i] =
          enzo::eos::apply_floor(TemperatureUnits * temperature[i] * mol_weight /
                                     enzo::eos::apply_floor(BaryonField[DensNum][i], tiny_number),
                                 min_temperature);
  else {
    /* Find Multi-species fields. */

    enzo::ctx::PhysicsContextOptions sp_opts;
    sp_opts.include_hydro = false;
    sp_opts.require_species = true;
    sp_opts.include_units = false;
    const auto sp_ctx = this->BuildPhysicsContext(sp_opts);

    /* Compute temperature with mu calculated directly. */

    for (Eint i = 0; i < size; i++) {
      Real number_density =
          0.25 * (BaryonField[sp_ctx.species.HeI][i] + BaryonField[sp_ctx.species.HeII][i] +
                  BaryonField[sp_ctx.species.HeIII][i]) +
          BaryonField[sp_ctx.species.HI][i] + BaryonField[sp_ctx.species.HII][i] +
          BaryonField[sp_ctx.species.De][i];

      /* Add in H2. */

      if (MultiSpecies > 1)
        number_density +=
            BaryonField[sp_ctx.species.HM][i] +
            0.5 * (BaryonField[sp_ctx.species.H2I][i] + BaryonField[sp_ctx.species.H2II][i]);

      if (MetalFieldPresent)
        number_density += BaryonField[MetalNum][i] * inv_metal_mol;

      /* Ignore deuterium. */

      temperature[i] *= TemperatureUnits / enzo::eos::apply_floor(number_density, tiny_number);
      temperature[i] =
          enzo::eos::apply_floor(temperature[i], static_cast<Real>(MINIMUM_TEMPERATURE));
    }
  }

  return SUCCESS;
}
