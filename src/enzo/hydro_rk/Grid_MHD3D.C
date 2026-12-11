/***********************************************************************
/
/  GRID CLASS (COMPUTE 3D MHD FLUXES)
/
/  written by: Peng Wang
/  date:       June, 2007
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

Eint MHDSweepX(Real **Prim, Real **Flux3D, Eint GridDimension[], Eint GridStartIndex[],
               FLOAT **CellWidth, Real dtdx, Real min_coeff, Eint fallback);
Eint MHDSweepY(Real **Prim, Real **Flux3D, Eint GridDimension[], Eint GridStartIndex[],
               FLOAT **CellWidth, Real dtdx, Real min_coeff, Eint fallback);
Eint MHDSweepZ(Real **Prim, Real **Flux3D, Eint GridDimension[], Eint GridStartIndex[],
               FLOAT **CellWidth, Real dtdx, Real min_coeff, Eint fallback);
Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);

Eint grid::MHD3D(Real **Prim, Real **dU, Real dt, fluxes *SubgridFluxes[], Eint NumberOfSubgrids,
                 Real fluxcoef, Real min_coeff, Eint fallback)
/* 
     Input:  U[NEQ_SRHYDRO][GridDimension^3]: the conserved variables vector 
                                              including ghost zones.
             Prim[NEQ_SRHYDRO+1][GridDimension^3]:
     Output: dU[NEQ_SRHYDRO][activesize^3]: the spatial differenced value without 
                                            ghost zones.
             SubgridFluxes:
  */
{
  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  for (Eint dim = 0; dim < GridRank; dim++) {
  }

  Real *Flux3D[NEQ_MHD + NSpecies + NColor];

  Eint fluxsize = 1;
  for (Eint dim = 0; dim < GridRank; dim++) {
    fluxsize *= (GridDimension[dim] - 2 * NumberOfGhostZones + 1);
  }

  for (Eint dim = 0; dim < GridRank; dim++) {
  }

  Eint Xactivesize = GridDimension[0] - 2 * NumberOfGhostZones;
  Eint Yactivesize = GridDimension[1] > 1 ? GridDimension[1] - 2 * NumberOfGhostZones : 1;
  Eint Zactivesize = GridDimension[2] > 1 ? GridDimension[2] - 2 * NumberOfGhostZones : 1;

  for (Eint field = 0; field < NEQ_MHD + NSpecies + NColor; field++) {
    Flux3D[field] = new Real[fluxsize];
  }
  for (Eint field = 0; field < NEQ_MHD + NSpecies + NColor; field++) {
    for (Eint i = 0; i < fluxsize; i++) {
      Flux3D[field][i] = 0.0;
    }
  }

  FLOAT a = 1, dadt;

  /* If using comoving coordinates, multiply dx by a(n+1/2).
     In one fell swoop, this recasts the equations solved by solver
     in comoving form (except for the expansion terms which are taken
     care of elsewhere). */

  if (ComovingCoordinates) {
    if (CosmologyComputeExpansionFactor(Time + 0.5 * dtFixed, &a, &dadt) == FAIL) {
      enzo::print(stderr, "Error in CosmologyComputeExpansionFactors.\n");
      return FAIL;
    }
  }

  const Eint offset[3] = {1, Xactivesize + 1, (Xactivesize + 1) * (Yactivesize + 1)};

  // compute flux at cell faces in x direction
  FLOAT dtdx = dt / (a * CellWidth[0][0]);
  if (MHDSweepX(Prim, Flux3D, GridDimension, GridStartIndex, CellWidth, dtdx, min_coeff,
                fallback) == FAIL) {
    return FAIL;
  }

  // Update dU
  Eint iflux, ifluxp1, n;
  if (Coordinate == Cartesian) {
    for (Eint field = 0; field < NEQ_MHD + NSpecies + NColor; field++) {
      n = 0;
      for (Eint k = 0; k < Zactivesize; k++) {
        for (Eint j = 0; j < Yactivesize; j++) {
          iflux = (Xactivesize + 1) * (j + k * (Yactivesize + 1));
          for (Eint i = 0; i < Xactivesize; i++, n++, iflux++) {
            ifluxp1 = iflux + offset[0];
            dU[field][n] = -(Flux3D[field][ifluxp1] - Flux3D[field][iflux]) * dtdx;
          }
        }
      }
    }

  }  // ENDIF Cartesian

  FLOAT geofacr, geofacl;

  if (Coordinate == Cylindrical) {
    FLOAT xl, xr, xc;
    Eint n = 0, i1;
    for (Eint k = 0; k < Zactivesize; k++) {
      for (Eint j = 0; j < Yactivesize; j++) {
        for (Eint i = 0; i < Xactivesize; i++, n++) {
          iflux = i + (Xactivesize + 1) * (j + k * (Yactivesize + 1));
          i1 = i + GridStartIndex[0];
          xl = CellLeftEdge[0][i1];
          xc = xl + 0.5 * CellWidth[0][i1];
          xr = xl + CellWidth[0][i1];
          geofacr = xr / xc;
          geofacl = xl / xc;
          for (Eint field = 0; field < NEQ_MHD + NSpecies + NColor; field++) {
            dU[field][n] =
                -(geofacr * Flux3D[field][iflux + 1] - geofacl * Flux3D[field][iflux]) * dtdx;
          }
        }
      }
    }
  }

  if (FluxCorrection) {
    if (this->SaveMHDSubgridFluxes(SubgridFluxes, NumberOfSubgrids, Flux3D, 0, fluxcoef, dt) ==
        FAIL) {
      return FAIL;
    }
  }

  // Sweep Y

  if (GridRank > 1) {
    dtdx = dt / (a * CellWidth[1][0]);
    // compute flux in y direction
    if (MHDSweepY(Prim, Flux3D, GridDimension, GridStartIndex, CellWidth, dtdx, min_coeff,
                  fallback) == FAIL)
      return FAIL;

    // Update dU
    Eint n;
    if (Coordinate == Cartesian || Coordinate == Cylindrical) {
      for (Eint field = 0; field < NEQ_MHD + NSpecies + NColor; field++) {
        n = 0;
        for (Eint k = 0; k < Zactivesize; k++) {
          for (Eint j = 0; j < Yactivesize; j++) {
            iflux = (Xactivesize + 1) * (j + k * (Yactivesize + 1));
            for (Eint i = 0; i < Xactivesize; i++, n++, iflux++) {
              ifluxp1 = iflux + offset[1];
              dU[field][n] -= (Flux3D[field][ifluxp1] - Flux3D[field][iflux]) * dtdx;
            }
          }
        }
      }

      if (FluxCorrection) {
        if (this->SaveMHDSubgridFluxes(SubgridFluxes, NumberOfSubgrids, Flux3D, 1, fluxcoef, dt) ==
            FAIL) {
          return FAIL;
        }
      }
    }
  }  // ENDIF GridRank > 1

  // Sweep Z

  if (GridRank > 2) {
    dtdx = dt / (a * CellWidth[2][0]);
    // compute flux in z direction
    if (MHDSweepZ(Prim, Flux3D, GridDimension, GridStartIndex, CellWidth, dtdx, min_coeff,
                  fallback) == FAIL)
      return FAIL;

    // Update dU
    if (Coordinate == Cartesian) {
      Eint n;
      for (Eint field = 0; field < NEQ_MHD + NSpecies + NColor; field++) {
        n = 0;
        for (Eint k = 0; k < Zactivesize; k++) {
          for (Eint j = 0; j < Yactivesize; j++) {
            iflux = (Xactivesize + 1) * (j + k * (Yactivesize + 1));
            for (Eint i = 0; i < Xactivesize; i++, n++, iflux++) {
              ifluxp1 = iflux + offset[2];
              dU[field][n] -= (Flux3D[field][ifluxp1] - Flux3D[field][iflux]) * dtdx;
            }
          }
        }
      }
    }

    if (Coordinate == Cylindrical) {
      FLOAT xc;
      Eint n = 0, i1;
      for (Eint k = 0; k < Zactivesize; k++) {
        for (Eint j = 0; j < Yactivesize; j++) {
          for (Eint i = 0; i < Xactivesize; i++, n++) {
            iflux = i + (Xactivesize + 1) * (j + k * (Yactivesize + 1));
            ifluxp1 = i + (Xactivesize + 1) * (j + (k + 1) * (Yactivesize + 1));
            i1 = i + GridStartIndex[0];
            xc = CellLeftEdge[0][i1] + 0.5 * CellWidth[0][i1];
            for (Eint field = 0; field < NEQ_HYDRO + NSpecies + NColor; field++) {
              dU[field][n] -= (Flux3D[field][ifluxp1] - Flux3D[field][iflux]) * dtdx / xc;
            }
          }
        }
      }
    }

    if (FluxCorrection) {
      if (this->SaveMHDSubgridFluxes(SubgridFluxes, NumberOfSubgrids, Flux3D, 2, fluxcoef, dt) ==
          FAIL) {
        return FAIL;
      }
    }
  }

  for (Eint field = 0; field < NEQ_MHD + NSpecies + NColor; field++) {
    delete[] Flux3D[field];
  }

  return SUCCESS;
}
