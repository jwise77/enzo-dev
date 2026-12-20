/***********************************************************************
/
/  GRID CLASS (SAVE SUBGRID BOUNDARY FLUXES — HYDRO & MHD RK)
/
/  written by: Peng Wang
/  date:       May, 2007
/  modified1:  Unified Hydro and MHD subgrid flux accumulation
/
************************************************************************/

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "TopGridData.h"
#include "Grid.h"
#include "EnzoGridContext.h"

namespace {

Eint SaveRKSubgridFluxesImpl(grid &g, Eint ProcessorNumber, Eint GridRank,
                             const Eint GridDimension[], const FLOAT GridLeftEdge[],
                             FLOAT *const CellWidth[], FLOAT Time, Real dtFixed,
                             fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Real *Flux3D[],
                             Eint flux, Real fluxcoef, Eint neq, bool is_mhd,
                             Eint NumberOfBaryonFields) {
  if (ProcessorNumber != MyProcessorNumber || NumberOfSubgrids <= 0) {
    return SUCCESS;
  }

  enzo::ctx::PhysicsContextOptions opts;
  opts.include_hydro = true;
  opts.include_mhd = is_mhd;
  opts.require_phi_for_mhd_rk = is_mhd;
  opts.include_cr = (CRModel != 0);
  opts.include_species = (MultiSpecies != 0);
  opts.include_colours = true;
  opts.include_units = false;
  const auto ctx = g.BuildPhysicsContext(opts);

  Eint bf_map[MAX_NUMBER_OF_BARYON_FIELDS];
  for (Eint i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; ++i) {
    bf_map[i] = -1;
  }
  bf_map[iD] = ctx.hydro.Dens;
  bf_map[iS1] = ctx.hydro.Vel1;
  bf_map[iS2] = ctx.hydro.Vel2;
  bf_map[iS3] = ctx.hydro.Vel3;
  bf_map[iEtot] = ctx.hydro.TE;
  if (DualEnergyFormalism) {
    bf_map[iEint] = ctx.hydro.GE;
  }
  if (is_mhd) {
    bf_map[iBx] = ctx.mhd.B1;
    bf_map[iBy] = ctx.mhd.B2;
    bf_map[iBz] = ctx.mhd.B3;
    bf_map[iPhi] = ctx.mhd.Phi;
    if (CRModel) {
      bf_map[iCR] = ctx.hydro.CR;
    }
  }

  Eint nfield = neq;
  if (MultiSpecies) {
    bf_map[nfield++] = ctx.species.HI;
    bf_map[nfield++] = ctx.species.HII;
    bf_map[nfield++] = ctx.species.HeI;
    bf_map[nfield++] = ctx.species.HeII;
    bf_map[nfield++] = ctx.species.HeIII;
    if (MultiSpecies > 1) {
      bf_map[nfield++] = ctx.species.HM;
      bf_map[nfield++] = ctx.species.H2I;
      bf_map[nfield++] = ctx.species.H2II;
    }
    if (MultiSpecies > 2) {
      bf_map[nfield++] = ctx.species.DI;
      bf_map[nfield++] = ctx.species.DII;
      bf_map[nfield++] = ctx.species.HDI;
    }
  }
  if (ctx.colours.Metal != -1) {
    bf_map[nfield++] = ctx.colours.Metal;
    if (StarMakerTypeIaSNe) {
      bf_map[nfield++] = ctx.colours.MetalIa;
    }
    if (StarMakerTypeIISNeMetalField) {
      bf_map[nfield++] = ctx.colours.MetalII;
    }
    if (MultiMetals || TestProblemData.MultiMetals) {
      bf_map[nfield++] = ctx.colours.Metal + 1;
      bf_map[nfield++] = ctx.colours.Metal + 2;
    }
  }
  if (ctx.colours.SNColour != -1) {
    bf_map[nfield++] = ctx.colours.SNColour;
  }

  Eint Start[MAX_DIMENSION], End[MAX_DIMENSION], Dim[MAX_DIMENSION], Activesize[MAX_DIMENSION];

  Activesize[0] = GridDimension[0] - 2 * NumberOfGhostZones;
  Activesize[1] = GridDimension[1] > 1 ? GridDimension[1] - 2 * NumberOfGhostZones : 1;
  Activesize[2] = GridDimension[2] > 1 ? GridDimension[2] - 2 * NumberOfGhostZones : 1;

  FLOAT a = 1, dadt;
  if (ComovingCoordinates) {
    if (CosmologyComputeExpansionFactor(Time + 0.5 * dtFixed, &a, &dadt) == FAIL) {
      enzo::print(stderr, "Error in CosmologyComputeExpansionFactors.\n");
      return FAIL;
    }
  }

  for (Eint subgrid = 0; subgrid < NumberOfSubgrids; ++subgrid) {
    for (Eint dim = 0; dim < MAX_DIMENSION; ++dim) {
      Start[dim] = 0;
      End[dim] = 0;
    }

    for (Eint dim = 0; dim < GridRank; ++dim) {
      Start[dim] =
          SubgridFluxes[subgrid]->LeftFluxStartGlobalIndex[flux][dim] -
          enzo::nint<std::int64_t>((GridLeftEdge[dim] - DomainLeftEdge[dim]) / CellWidth[dim][0]);
      End[dim] =
          SubgridFluxes[subgrid]->LeftFluxEndGlobalIndex[flux][dim] -
          enzo::nint<std::int64_t>((GridLeftEdge[dim] - DomainLeftEdge[dim]) / CellWidth[dim][0]);
      End[flux] = Start[flux];
    }

    for (Eint dim = 0; dim < MAX_DIMENSION; ++dim) {
      Dim[dim] = End[dim] - Start[dim] + 1;
    }

    Eint Offset = SubgridFluxes[subgrid]->RightFluxStartGlobalIndex[flux][flux] -
                  SubgridFluxes[subgrid]->LeftFluxStartGlobalIndex[flux][flux] + 1;
    for (Eint dim = 0; dim < flux; ++dim) {
      Offset *= (Activesize[dim] + 1);
    }

    const FLOAT dtdx = dtFixed / (a * CellWidth[flux][0]);
    for (Eint rk_field = 0; rk_field < nfield; ++rk_field) {
      const Eint bf_field = bf_map[rk_field];
      if (bf_field < 0 || bf_field >= NumberOfBaryonFields) {
        continue;
      }
      for (Eint k = Start[2]; k <= End[2]; ++k) {
        for (Eint j = Start[1]; j <= End[1]; ++j) {
          for (Eint i = Start[0]; i <= End[0]; ++i) {
            const Eint iflux =
                (k - Start[2]) * Dim[1] * Dim[0] + (j - Start[1]) * Dim[0] + (i - Start[0]);
            const Eint igridflux =
                i + j * (Activesize[0] + 1) + k * (Activesize[0] + 1) * (Activesize[1] + 1);
            SubgridFluxes[subgrid]->LeftFluxes[bf_field][flux][iflux] +=
                fluxcoef * Flux3D[rk_field][igridflux] * dtdx;
            SubgridFluxes[subgrid]->RightFluxes[bf_field][flux][iflux] +=
                fluxcoef * Flux3D[rk_field][igridflux + Offset] * dtdx;
          }
        }
      }
    }
  }

  return SUCCESS;
}

}  // namespace

Eint grid::SaveSubgridFluxes(fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Real *Flux3D[],
                             Eint flux, Real fluxcoef, Real /*dt*/) {
  return SaveRKSubgridFluxesImpl(*this, ProcessorNumber, GridRank, GridDimension, GridLeftEdge,
                                 CellWidth, Time, dtFixed, SubgridFluxes, NumberOfSubgrids, Flux3D,
                                 flux, fluxcoef, NEQ_HYDRO, false, NumberOfBaryonFields);
}

Eint grid::SaveMHDSubgridFluxes(fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Real *Flux3D[],
                                Eint flux, Real fluxcoef, Real /*dt*/) {
  return SaveRKSubgridFluxesImpl(*this, ProcessorNumber, GridRank, GridDimension, GridLeftEdge,
                                 CellWidth, Time, dtFixed, SubgridFluxes, NumberOfSubgrids, Flux3D,
                                 flux, fluxcoef, NEQ_MHD, true, NumberOfBaryonFields);
}
