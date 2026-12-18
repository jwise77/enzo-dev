/***********************************************************************
/
/  GRID CLASS (COMPUTE 3D HYDRO & MHD FLUXES)
/
/  written by: Peng Wang
/  date:       May, 2007
/  modified1:  Unified 3D Hydro and MHD directional flux divergence
/
************************************************************************/

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <cstddef>
#include <type_traits>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "TopGridData.h"
#include "Grid.h"
#include "EnzoScratchPool.h"
#include "HydroMHDSweep.h"

namespace {

template <bool IsMHD>
Eint Compute3DFluxDivergence(grid *this_grid, Eint ProcessorNumber, Eint GridRank,
                             Eint GridDimension[], Eint GridStartIndex[], FLOAT *CellLeftEdge[],
                             FLOAT *CellWidth[], FLOAT Time, Real dtFixed, Real **Prim, Real **dU,
                             Real dt, fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Real fluxcoef,
                             Real min_coeff, Eint fallback) {
  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  const Eint neq = IsMHD ? NEQ_MHD : NEQ_HYDRO;
  const Eint ntotal = neq + NSpecies + NColor;

  Eint fluxsize = 1;
  for (Eint dim = 0; dim < GridRank; ++dim) {
    fluxsize *= (GridDimension[dim] - 2 * NumberOfGhostZones + 1);
  }

  const Eint Xactivesize = GridDimension[0] - 2 * NumberOfGhostZones;
  const Eint Yactivesize = GridDimension[1] > 1 ? GridDimension[1] - 2 * NumberOfGhostZones : 1;
  const Eint Zactivesize = GridDimension[2] > 1 ? GridDimension[2] - 2 * NumberOfGhostZones : 1;

  enzo::ScratchScope scratch;
  Real **Flux3D = scratch.alloc<Real *>(static_cast<std::size_t>(ntotal));
  Real *flux_buf = scratch.alloc_zeroed<Real>(static_cast<std::size_t>(ntotal) *
                                              static_cast<std::size_t>(fluxsize));
  for (Eint field = 0; field < ntotal; ++field) {
    Flux3D[field] = flux_buf + static_cast<std::size_t>(field) * static_cast<std::size_t>(fluxsize);
  }

  FLOAT a = 1, dadt;
  if (ComovingCoordinates) {
    if (CosmologyComputeExpansionFactor(Time + 0.5 * dtFixed, &a, &dadt) == FAIL) {
      enzo::print(stderr, "Error in CosmologyComputeExpansionFactors.\n");
      return FAIL;
    }
  }

  using DtdxT = std::conditional_t<IsMHD, FLOAT, Real>;
  const Eint offset[3] = {1, Xactivesize + 1, (Xactivesize + 1) * (Yactivesize + 1)};

  auto apply_cartesian_flux_div = [&](Eint dim, DtdxT dtdx) {
    const Eint off = offset[dim];
    for (Eint field = 0; field < ntotal; ++field) {
      Eint n = 0;
      for (Eint k = 0; k < Zactivesize; ++k) {
        for (Eint j = 0; j < Yactivesize; ++j) {
          Eint iflux = (Xactivesize + 1) * (j + k * (Yactivesize + 1));
          for (Eint i = 0; i < Xactivesize; ++i, ++n, ++iflux) {
            const Real delta = (Flux3D[field][iflux + off] - Flux3D[field][iflux]) * dtdx;
            if (dim == 0) {
              dU[field][n] = -delta;
            } else {
              dU[field][n] -= delta;
            }
          }
        }
      }
    }
  };

  auto save_subgrid_fluxes = [&](Eint dim) -> Eint {
    if (!FluxCorrection) {
      return SUCCESS;
    }
    if constexpr (IsMHD) {
      return this_grid->SaveMHDSubgridFluxes(SubgridFluxes, NumberOfSubgrids, Flux3D, dim, fluxcoef,
                                             dt);
    } else {
      return this_grid->SaveSubgridFluxes(SubgridFluxes, NumberOfSubgrids, Flux3D, dim, fluxcoef,
                                          dt);
    }
  };

  // Sweep X
  DtdxT dtdx = dt / (a * CellWidth[0][0]);
  if (enzo::rk::SweepDirection<0, IsMHD>(Prim, Flux3D, GridDimension, GridStartIndex,
                                         static_cast<Real>(dtdx), min_coeff, fallback) == FAIL) {
    return FAIL;
  }

  if (Coordinate == Cartesian) {
    apply_cartesian_flux_div(0, dtdx);
  }
  if constexpr (!IsMHD) {
    if (Coordinate == Spherical) {
      for (Eint field = 0; field < ntotal; ++field) {
        Eint n = 0;
        for (Eint k = 0; k < Zactivesize; ++k) {
          for (Eint j = 0; j < Yactivesize; ++j) {
            for (Eint i = 0; i < Xactivesize; ++i, ++n) {
              const Eint iflux = i + (Xactivesize + 1) * (j + k * (Yactivesize + 1));
              const Eint i1 = i + GridStartIndex[0];
              const FLOAT xl = CellLeftEdge[0][i1];
              const FLOAT xc = xl + 0.5 * CellWidth[0][i1];
              const FLOAT xr = xl + CellWidth[0][i1];
              const FLOAT geofacr = xr * xr / (xc * xc);
              const FLOAT geofacl = xl * xl / (xc * xc);
              dU[field][n] =
                  -(geofacr * Flux3D[field][iflux + 1] - geofacl * Flux3D[field][iflux]) * dtdx;
            }
          }
        }
      }
    }
  } else {
    if (Coordinate == Cylindrical) {
      Eint n = 0;
      for (Eint k = 0; k < Zactivesize; ++k) {
        for (Eint j = 0; j < Yactivesize; ++j) {
          for (Eint i = 0; i < Xactivesize; ++i, ++n) {
            const Eint iflux = i + (Xactivesize + 1) * (j + k * (Yactivesize + 1));
            const Eint i1 = i + GridStartIndex[0];
            const FLOAT xl = CellLeftEdge[0][i1];
            const FLOAT xc = xl + 0.5 * CellWidth[0][i1];
            const FLOAT xr = xl + CellWidth[0][i1];
            const FLOAT geofacr = xr / xc;
            const FLOAT geofacl = xl / xc;
            for (Eint field = 0; field < ntotal; ++field) {
              dU[field][n] =
                  -(geofacr * Flux3D[field][iflux + 1] - geofacl * Flux3D[field][iflux]) * dtdx;
            }
          }
        }
      }
    }
  }
  if (save_subgrid_fluxes(0) == FAIL) {
    return FAIL;
  }

  // Sweep Y
  if (GridRank > 1) {
    dtdx = dt / (a * CellWidth[1][0]);
    if (enzo::rk::SweepDirection<1, IsMHD>(Prim, Flux3D, GridDimension, GridStartIndex,
                                           static_cast<Real>(dtdx), min_coeff, fallback) == FAIL) {
      return FAIL;
    }

    if constexpr (!IsMHD) {
      if (Coordinate == Cartesian) {
        apply_cartesian_flux_div(1, dtdx);
      }
      if (Coordinate == Spherical) {
        for (Eint field = 0; field < ntotal; ++field) {
          Eint n = 0;
          for (Eint k = 0; k < Zactivesize; ++k) {
            for (Eint j = 0; j < Yactivesize; ++j) {
              for (Eint i = 0; i < Xactivesize; ++i, ++n) {
                const Eint iflux = i + (Xactivesize + 1) * (j + k * (Yactivesize + 1));
                const Eint ifluxp1 = iflux + offset[1];
                const Eint i1 = i + GridStartIndex[0];
                const Eint j1 = j + GridStartIndex[1];
                const FLOAT yl = CellLeftEdge[1][j1];
                const FLOAT yc = yl + 0.5 * CellWidth[1][j1];
                const FLOAT yr = yl + CellWidth[1][j1];
                const FLOAT xc = CellLeftEdge[0][i1] + 0.5 * CellWidth[0][i1];
                const FLOAT sinyc = sin(yc);
                const FLOAT geofacr = sin(yr) / (xc * sinyc);
                const FLOAT geofacl = sin(yl) / (xc * sinyc);
                dU[field][n] -=
                    (geofacr * Flux3D[field][ifluxp1] - geofacl * Flux3D[field][iflux]) * dtdx;
              }
            }
          }
        }
      }
      if (save_subgrid_fluxes(1) == FAIL) {
        return FAIL;
      }
    } else {
      if (Coordinate == Cartesian || Coordinate == Cylindrical) {
        apply_cartesian_flux_div(1, dtdx);
        if (save_subgrid_fluxes(1) == FAIL) {
          return FAIL;
        }
      }
    }
  }

  // Sweep Z
  if (GridRank > 2) {
    dtdx = dt / (a * CellWidth[2][0]);
    if (enzo::rk::SweepDirection<2, IsMHD>(Prim, Flux3D, GridDimension, GridStartIndex,
                                           static_cast<Real>(dtdx), min_coeff, fallback) == FAIL) {
      return FAIL;
    }

    if (Coordinate == Cartesian) {
      apply_cartesian_flux_div(2, dtdx);
    }
    if constexpr (!IsMHD) {
      if (Coordinate == Spherical) {
        for (Eint field = 0; field < ntotal; ++field) {
          Eint n = 0;
          for (Eint k = 0; k < Zactivesize; ++k) {
            for (Eint j = 0; j < Yactivesize; ++j) {
              for (Eint i = 0; i < Xactivesize; ++i, ++n) {
                const Eint iflux = i + (Xactivesize + 1) * (j + k * (Yactivesize + 1));
                const Eint ifluxp1 = iflux + offset[2];
                const Eint i1 = i + GridStartIndex[0];
                const Eint j1 = j + GridStartIndex[1];
                const FLOAT xc = CellLeftEdge[0][i1] + 0.5 * CellWidth[0][i1];
                const FLOAT yc = CellLeftEdge[1][j1] + 0.5 * CellWidth[1][j1];
                dU[field][n] -=
                    (Flux3D[field][ifluxp1] - Flux3D[field][iflux]) * dtdx / (xc * sin(yc));
              }
            }
          }
        }
      }
    } else {
      if (Coordinate == Cylindrical) {
        Eint n = 0;
        for (Eint k = 0; k < Zactivesize; ++k) {
          for (Eint j = 0; j < Yactivesize; ++j) {
            for (Eint i = 0; i < Xactivesize; ++i, ++n) {
              const Eint iflux = i + (Xactivesize + 1) * (j + k * (Yactivesize + 1));
              const Eint ifluxp1 = iflux + offset[2];
              const Eint i1 = i + GridStartIndex[0];
              const FLOAT xc = CellLeftEdge[0][i1] + 0.5 * CellWidth[0][i1];
              for (Eint field = 0; field < ntotal; ++field) {
                dU[field][n] -= (Flux3D[field][ifluxp1] - Flux3D[field][iflux]) * dtdx / xc;
              }
            }
          }
        }
      }
    }

    if (save_subgrid_fluxes(2) == FAIL) {
      return FAIL;
    }
  }

  return SUCCESS;
}

}  // namespace

Eint grid::Hydro3D(Real **Prim, Real **dU, Real dt, fluxes *SubgridFluxes[], Eint NumberOfSubgrids,
                   Real fluxcoef, Real min_coeff, Eint fallback) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }
  return Compute3DFluxDivergence<false>(
      this, ProcessorNumber, GridRank, GridDimension, GridStartIndex, CellLeftEdge, CellWidth, Time,
      dtFixed, Prim, dU, dt, SubgridFluxes, NumberOfSubgrids, fluxcoef, min_coeff, fallback);
}

Eint grid::MHD3D(Real **Prim, Real **dU, Real dt, fluxes *SubgridFluxes[], Eint NumberOfSubgrids,
                 Real fluxcoef, Real min_coeff, Eint fallback) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }
  return Compute3DFluxDivergence<true>(
      this, ProcessorNumber, GridRank, GridDimension, GridStartIndex, CellLeftEdge, CellWidth, Time,
      dtFixed, Prim, dU, dt, SubgridFluxes, NumberOfSubgrids, fluxcoef, min_coeff, fallback);
}
