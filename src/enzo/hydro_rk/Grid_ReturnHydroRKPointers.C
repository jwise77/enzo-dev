/***********************************************************************
/
/  GRID CLASS (RETURNS AN ARRAY OF POINTERS THAT ARE COMPATIBLE WITH
/              THE HYDRO_RK SOLVERS)
/
/  written by: John Wise
/  date:       July, 2009
/  modified1:
/
************************************************************************/

#include <math.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "TopGridData.h"
#include "Grid.h"

namespace {

Eint ReturnHydroRKPointersImpl(grid &g, Real *const *Fields, Real **Prim,
                               bool ReturnMassFractions) {
  enzo::ctx::PhysicsContextOptions opts;
  opts.include_hydro = true;
  opts.include_mhd = (HydroMethod == MHD_RK);
  opts.require_phi_for_mhd_rk = (HydroMethod == MHD_RK);
  opts.include_cr = true;
  opts.include_species = true;
  opts.include_colours = true;
  opts.include_units = false;

  const auto ctx = g.BuildPhysicsContext(opts);

  Eint n0 = 0;
  if (HydroMethod == HD_RK) {
    n0 = NEQ_HYDRO;
  } else if (HydroMethod == MHD_RK) {
    n0 = NEQ_MHD;
  }
  Eint nfield = n0;

  Prim[iden] = Fields[ctx.hydro.Dens];
  Prim[ivx] = Fields[ctx.hydro.Vel1];
  Prim[ivy] = Fields[ctx.hydro.Vel2];
  Prim[ivz] = Fields[ctx.hydro.Vel3];
  Prim[ietot] = Fields[ctx.hydro.TE];
  if (DualEnergyFormalism) {
    Prim[ieint] = Fields[ctx.hydro.GE];
  }

  if (HydroMethod == MHD_RK) {
    Prim[iBx] = Fields[ctx.mhd.B1];
    Prim[iBy] = Fields[ctx.mhd.B2];
    Prim[iBz] = Fields[ctx.mhd.B3];
    Prim[iPhi] = Fields[ctx.mhd.Phi];
  }

  if (HydroMethod == MHD_RK && CRModel && iCR >= 0) {
    Prim[iCR] = Fields[ctx.hydro.CR];
  }

  /* Add the species */

  if (MultiSpecies) {
    Prim[nfield++] = Fields[ctx.species.HI];
    Prim[nfield++] = Fields[ctx.species.HII];
    Prim[nfield++] = Fields[ctx.species.HeI];
    Prim[nfield++] = Fields[ctx.species.HeII];
    Prim[nfield++] = Fields[ctx.species.HeIII];

    if (MultiSpecies > 1) {
      Prim[nfield++] = Fields[ctx.species.HM];
      Prim[nfield++] = Fields[ctx.species.H2I];
      Prim[nfield++] = Fields[ctx.species.H2II];
    }

    if (MultiSpecies > 2) {
      Prim[nfield++] = Fields[ctx.species.DI];
      Prim[nfield++] = Fields[ctx.species.DII];
      Prim[nfield++] = Fields[ctx.species.HDI];
    }
  }

  /* Add the colours (NColor is determined in EvolveLevel) */

  if (ctx.colours.Metal != -1) {
    Prim[nfield++] = Fields[ctx.colours.Metal];
    if (StarMakerTypeIaSNe) {
      Prim[nfield++] = Fields[ctx.colours.MetalIa];
    }
    if (StarMakerTypeIISNeMetalField) {
      Prim[nfield++] = Fields[ctx.colours.MetalII];
    }
    if (MultiMetals || TestProblemData.MultiMetals) {
      Prim[nfield++] = Fields[ctx.colours.Metal + 1];
      Prim[nfield++] = Fields[ctx.colours.Metal + 2];
    }
  }

  if (ctx.colours.SNColour != -1) {
    Prim[nfield++] = Fields[ctx.colours.SNColour];
  }

  /* Convert the species and color fields into mass fractions */

  if (ReturnMassFractions) {
    for (Eint n = n0; n < nfield; n++) {
      for (Eint i = 0; i < ctx.size; i++) {
        Prim[n][i] /= Prim[iden][i];
      }
    }
  }

  return SUCCESS;
}

}  // namespace

Eint grid::ReturnHydroRKPointers(Real **Prim, bool ReturnMassFractions) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  }
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }
  return ReturnHydroRKPointersImpl(*this, BaryonField, Prim, ReturnMassFractions);
}

Eint grid::ReturnOldHydroRKPointers(Real **Prim, bool ReturnMassFractions) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kOldBaryons, enzo::target::AccessMode::kReadOnly);
  }
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }
  return ReturnHydroRKPointersImpl(*this, OldBaryonField, Prim, ReturnMassFractions);
}
