/***********************************************************************
/
/  COMPUTE FLUX IN Z DIRECTION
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

Eint HydroSweepZ(Real **Prim, Real **Flux3D, Eint GridDimension[], Eint GridStartIndex[],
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
    FluxLine[field] = new Real[Zactivesize + 1];
  }

  for (Eint field = 0; field < NEQ_HYDRO + NSpecies + NColor - idual; field++) {
    Prim1[field] = new Real[GridDimension[2]];
  }

  Eint extra = (ReconstructionMethod == PPM);
  for (Eint field = 0; field < NEQ_HYDRO - idual; field++) {
    priml[field] = new Real[Zactivesize + 1 + extra];
    primr[field] = new Real[Zactivesize + 1 + extra];
  }

  for (Eint field = 0; field < NSpecies; field++) {
    species[field] = new Real[Zactivesize + 1];
  }

  for (Eint field = 0; field < NColor; field++) {
    colors[field] = new Real[Zactivesize + 1];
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
  for (j = 0; j < Yactivesize; j++) {
    for (i = 0; i < Xactivesize; i++) {
      // copy the relevant part of U and Prim into U1 and Prim1
      for (k = 0; k < GridDimension[2]; k++) {
        igrid = (i + GridStartIndex[0]) + (j + GridStartIndex[1]) * GridDimension[0] +
                k * GridDimension[1] * GridDimension[0];
        Prim1[0][k] = Prim[iden][igrid];  // density
        vx = Prim[ivz][igrid];            // vx = vz
        vy = Prim[ivx][igrid];            // vy = vx
        vz = Prim[ivy][igrid];            // vz = vy

        if (DualEnergyFormalism) {
          Prim1[1][k] = Prim[ieint][igrid];
        } else {
          etot = Prim[ietot][igrid];
          v2 = vx * vx + vy * vy + vz * vz;
          Prim1[1][k] = etot - 0.5 * v2;
        }
        if (EOSType > 0) {
          Real h, cs, dpdrho, dpde;
          EOS(p, Prim[iden][igrid], Prim1[1][k], h, cs, dpdrho, dpde, EOSType, 0);
          Prim1[1][k] = p;
          // then compare pressures, not energies, if using floor
          Prim1[1][k] =
              enzo::max(Prim1[1][k], min_coeff * Prim1[0][k] * Prim1[0][k] * (Gamma - 1.0));
        } else
          // compare energies if using floor
          Prim1[1][k] = enzo::max(Prim1[1][k], min_coeff * Prim1[0][k]);

        Prim1[2][k] = vx;
        Prim1[3][k] = vy;
        Prim1[4][k] = vz;
      }

      for (Eint field = NEQ_HYDRO; field < NEQ_HYDRO + NSpecies + NColor; field++) {
        for (k = 0; k < GridDimension[2]; k++) {
          igrid = (i + GridStartIndex[0]) + (j + GridStartIndex[1]) * GridDimension[0] +
                  k * GridDimension[1] * GridDimension[0];
          Prim1[field - idual][k] = Prim[field][igrid];
        }
      }

      // compute FluxLine from U1 and Prim1
      if (HydroLine(Prim1, priml, primr, species, colors, FluxLine, Zactivesize, dtdx, 'z', i, j,
                    fallback) == FAIL) {
        enzo::print("HydroLine failed in SweepZ\n");
        cleanup();
        return FAIL;
      }

      // copy FluxLine to the corresponding part of Flux3D
      for (k = 0; k < Zactivesize + 1; k++) {
        iflux = i + (Xactivesize + 1) * (j + k * (Yactivesize + 1));
        Flux3D[iD][iflux] = FluxLine[iD][k];
        Flux3D[iS1][iflux] = FluxLine[iS2][k];
        Flux3D[iS2][iflux] = FluxLine[iS3][k];
        Flux3D[iS3][iflux] = FluxLine[iS1][k];
        Flux3D[iEtot][iflux] = FluxLine[iEtot][k];
        if (DualEnergyFormalism) {
          Flux3D[iEint][iflux] = FluxLine[iEint][k];
        }
        for (Eint field = NEQ_HYDRO; field < NEQ_HYDRO + NSpecies + NColor; field++) {
          Flux3D[field][iflux] = FluxLine[field][k];
        }
      }
    }
  }

  cleanup();

  return SUCCESS;
}
