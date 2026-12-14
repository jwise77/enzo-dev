/***********************************************************************
/
/  COMPUTE FLUX IN X DIRECTION
/
/  written by: Peng Wang
/  date:       May, 2007
/  modified1:
/
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <unistd.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EOS.h"
#include "phys_constants.h"

Eint HydroLine(Real **Prim, Real **priml, Real **primr, Real **species, Real **colors,
               Real **FluxLine, Eint ActiveSize, Real dtdx, char direc, Eint ij, Eint ik,
               Eint fallback);

Eint HydroSweepX(Real **Prim, Real **Flux3D, Eint GridDimension[], Eint GridStartIndex[],
                 FLOAT **CellWidth, Real dtdx, Real min_coeff, Eint fallback)
/*
    Input: U[NEQ_HYDRO][GridDimension^3].
           Prim[NEQ_HYDRO+1][GridDimension^3].
    Output: Flux3D[NEQ_HYDRO][(activesize+1)^3]
  */
{
  Eint i, j, k, iflux, igrid;
  Eint idual = (DualEnergyFormalism) ? 1 : 0;
  Real *FluxLine[NEQ_HYDRO + NSpecies + NColor];
  Real *Prim1[NEQ_HYDRO + NSpecies + NColor - idual];
  Real *priml[NEQ_HYDRO - idual], *primr[NEQ_HYDRO - idual], *species[NSpecies], *colors[NColor];

  Eint Xactivesize = GridDimension[0] - 2 * NumberOfGhostZones;
  Eint Yactivesize = GridDimension[1] > 1 ? GridDimension[1] - 2 * NumberOfGhostZones : 1;
  Eint Zactivesize = GridDimension[2] > 1 ? GridDimension[2] - 2 * NumberOfGhostZones : 1;

  for (Eint field = 0; field < NEQ_HYDRO + NSpecies + NColor; field++) {
    FluxLine[field] = new Real[Xactivesize + 1];
  }

  for (Eint field = 0; field < NEQ_HYDRO + NSpecies + NColor - idual; field++) {
    Prim1[field] = new Real[GridDimension[0]];
  }

  Eint extra = (ReconstructionMethod == PPM);
  //    fprintf(stderr, "extra %" ISYM"\n", extra);
  for (Eint field = 0; field < NEQ_HYDRO - idual; field++) {
    priml[field] = new Real[Xactivesize + 1 + extra];
    primr[field] = new Real[Xactivesize + 1 + extra];
  }

  for (Eint field = 0; field < NSpecies; field++) {
    species[field] = new Real[Xactivesize + 1];
  }

  for (Eint field = 0; field < NColor; field++) {
    colors[field] = new Real[Xactivesize + 1];
  }

  auto cleanup = [&]() {
    for (Eint field = 0; field < NEQ_HYDRO + NSpecies + NColor; field++) {
      delete[] FluxLine[field];
    }
    for (Eint field = 0; field < NEQ_HYDRO + NSpecies + NColor - idual; field++) {
      delete[] Prim1[field];
    }
    for (Eint field = 0; field < NEQ_HYDRO - idual; field++) {
      delete[] priml[field];
      delete[] primr[field];
    }
    for (Eint field = 0; field < NSpecies; field++) {
      delete[] species[field];
    }
    for (Eint field = 0; field < NColor; field++) {
      delete[] colors[field];
    }
  };

  Real etot, vx, vy, vz, v2, p = 0.0;
  for (k = 0; k < Zactivesize; k++) {
    for (j = 0; j < Yactivesize; j++) {
      for (i = 0; i < GridDimension[0]; i++) {
        // We only use density, internal energy, vi to do the reconstruction
        igrid = i + (j + GridStartIndex[1] + (k + GridStartIndex[2]) * GridDimension[1]) *
                        GridDimension[0];
        Prim1[0][i] = Prim[iden][igrid];
        vx = Prim[ivx][igrid];
        vy = Prim[ivy][igrid];
        vz = Prim[ivz][igrid];

        if (DualEnergyFormalism) {
          Prim1[1][i] = Prim[ieint][igrid];
        } else {
          etot = Prim[ietot][igrid];
          v2 = vx * vx + vy * vy + vz * vz;
          Prim1[1][i] = etot - 0.5 * v2;
        }
        if (EOSType > 0) {
          Real h, cs, dpdrho, dpde;
          EOS(p, Prim[iden][igrid], Prim1[1][i], h, cs, dpdrho, dpde, EOSType, 0);
          Prim1[1][i] = p;
          // then compare pressures, not energies, if using floor
          Prim1[1][i] =
              enzo::max(Prim1[1][i], min_coeff * Prim1[0][i] * Prim1[0][i] * (Gamma - 1.0));
        } else
          // compare energies if using floor
          Prim1[1][i] = enzo::max(Prim1[1][i], min_coeff * Prim1[0][i]);

        Prim1[2][i] = vx;
        Prim1[3][i] = vy;
        Prim1[4][i] = vz;
      }

      // Copy species & color fields
      for (Eint field = NEQ_HYDRO; field < NEQ_HYDRO + NSpecies + NColor; field++) {
        for (i = 0; i < GridDimension[0]; i++) {
          igrid = i + (j + GridStartIndex[1] + (k + GridStartIndex[2]) * GridDimension[1]) *
                          GridDimension[0];
          Prim1[field - idual][i] = Prim[field][igrid];
        }
      }

      // compute FluxLine from U1 and Prim1
      if (HydroLine(Prim1, priml, primr, species, colors, FluxLine, Xactivesize, dtdx, 'x', j, k,
                    fallback) == FAIL) {
        enzo::print("grid::HydroSweepX: HydroLine failed.\n");
        cleanup();
        return FAIL;
      }

      // copy FluxLine to the corresponding part of Flux3D
      for (Eint field = 0; field < NEQ_HYDRO + NSpecies + NColor; field++) {
        for (i = 0; i < Xactivesize + 1; i++) {
          iflux = i + (Xactivesize + 1) * (j + k * (Yactivesize + 1));
          Flux3D[field][iflux] = FluxLine[field][i];
        }
      }
    }
  }

  cleanup();

  return SUCCESS;
}
