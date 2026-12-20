/***********************************************************************
/
/  GRID CLASS (COMPUTE THE GAMMA FIELD)
/
/  written by: Greg Bryan
/  date:       May, 1999
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/
************************************************************************/

// Compute the ratio of specific heats.

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "EnzoEOS.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "fortran.def"
#include "Grid.h"
#include "EnzoGridContext.h"

/* function prototypes */

Eint grid::ComputeGammaField(Real *GammaField) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  }
  const Eint size = this->GetGridSize();

  if (MultiSpecies < 2)

    /* If molecular hydrogen is not being used, just use monotonic.
       (this should not really be called, but provide it just in case). */

    for (Eint i = 0; i < size; i++)
      GammaField[i] = Gamma;

  else {
    /* Find Multi-species fields. */

    enzo::ctx::PhysicsContextOptions sp_opts;
    sp_opts.include_hydro = false;
    sp_opts.require_species = true;
    sp_opts.include_units = false;
    const auto sp_ctx = this->BuildPhysicsContext(sp_opts);

    /* Compute the temperature. */

    this->ComputeTemperatureField(GammaField);

    /* Compute Gamma with molecular Hydrogen formula from Omukai & Nishi
       astro-ph/9811308 via centralized enzo::eos::compute_h2_gamma_eff. */

    for (Eint i = 0; i < size; i++) {
      const Real number_density =
          Real(0.25) * (BaryonField[sp_ctx.species.HeI][i] + BaryonField[sp_ctx.species.HeII][i] +
                        BaryonField[sp_ctx.species.HeIII][i]) +
          BaryonField[sp_ctx.species.HI][i] + BaryonField[sp_ctx.species.HII][i] +
          BaryonField[sp_ctx.species.De][i];

      const Real nH2 =
          Real(0.5) * (BaryonField[sp_ctx.species.H2I][i] + BaryonField[sp_ctx.species.H2II][i]);

      GammaField[i] = enzo::eos::compute_h2_gamma_eff(GammaField[i], number_density, nH2, Gamma);
    }

  }  // end: if (MultiSpecies < 2)

  return SUCCESS;
}
