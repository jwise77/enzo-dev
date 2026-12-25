/***********************************************************************
/
/  GRID CLASS (UNIFIED X/Y/Z WRAPPER FOR EULERIAN PPM SOLVER)
/
/  written by: John H. Wise
/  date:       May 2007
/  modified1:  Unified x/y/z sweeps via EulerSweepImpl<Axis> & ScratchScope
/
/  PURPOSE:
/    Perform a 1D directional Eulerian PPM/HLL/HLLC hydro sweep over a
/    2D slice perpendicular to Axis (0 = x, 1 = y, 2 = z) and save
/    subgrid boundary fluxes.
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "mctp/RankMCTracerStore.h"
#include "euler_sweep.h"
#include "EnzoDirectionalAxis.h"
#include "EnzoScratchPool.h"

namespace {

template <int Axis>
int EulerSweepImpl(grid *g, Real *BaryonField[], Real *AccelerationField[], int GridRank,
                   int GridDimension[], const int GridStartIndex[], const int GridEndIndex[],
                   Real dtFixed, int PPMDiffusionParameter, int PPMFlatteningParameter,
                   int PPMSteepeningParameter, int slice_idx, int NumberOfSubgrids,
                   fluxes *SubgridFluxes[], std::int64_t GridGlobalStart[], Real *CellWidthTemp[],
                   int GravityOn, int NumberOfColours, int colnum[], Real *pressure) {
  constexpr int d0 = enzo::axis::kCyclicMap[Axis][0];
  constexpr int d1 = enzo::axis::kCyclicMap[Axis][1];
  constexpr int d2 = enzo::axis::kCyclicMap[Axis][2];
  constexpr int idim = enzo::axis::kFaceTransverseAxes[Axis][0];
  constexpr int jdim = enzo::axis::kFaceTransverseAxes[Axis][1];
  int dim_p1 = Axis + 1;  // 1-based direction index for Fortran calcdiss

  int DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
  g->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum);
  const int vel_num[3] = {Vel1Num, Vel2Num, Vel3Num};

  const int n_active[3] = {
      GridEndIndex[0] - GridStartIndex[0] + 1,
      GridEndIndex[1] - GridStartIndex[1] + 1,
      GridEndIndex[2] - GridStartIndex[2] + 1,
  };
  int n_d2 = n_active[d2];

  Real MinimumPressure = tiny_number;

  const int dim0 = GridDimension[d0];
  const int dim1 = GridDimension[d1];
  const int size = dim0 * dim1;
  const std::size_t slice_elems = static_cast<std::size_t>(size);
  const std::size_t col_elems = static_cast<std::size_t>(NumberOfColours) * slice_elems;

  enzo::ScratchScope scratch;
  Real *dslice = scratch.alloc<Real>(slice_elems);
  Real *eslice = scratch.alloc<Real>(slice_elems);
  Real *uslice = scratch.alloc<Real>(slice_elems);
  Real *vslice = scratch.alloc<Real>(slice_elems);
  Real *wslice = scratch.alloc<Real>(slice_elems);
  Real *pslice = scratch.alloc<Real>(slice_elems);
  Real *grslice = GravityOn ? scratch.alloc<Real>(slice_elems) : nullptr;
  Real *geslice = DualEnergyFormalism ? scratch.alloc<Real>(slice_elems) : nullptr;
  Real *colslice = (NumberOfColours > 0) ? scratch.alloc<Real>(col_elems) : nullptr;

  Real *vel_slices[3] = {uslice, vslice, wslice};

  auto grid_index = [&](int c0, int c1) -> int {
    int coord[3];
    coord[d0] = c0;
    coord[d1] = c1;
    coord[d2] = slice_idx;
    return enzo::axis::cell_index_3d(coord[0], coord[1], coord[2], GridDimension[0],
                                     GridDimension[1]);
  };

  /* Copy from 3D baryon fields to 2D slice */

  for (int c1 = 0; c1 < dim1; ++c1) {
    const int base2 = c1 * dim0;

    for (int c0 = 0; c0 < dim0; ++c0) {
      const int index3 = grid_index(c0, c1);
      dslice[base2 + c0] = BaryonField[DensNum][index3];
      eslice[base2 + c0] = BaryonField[TENum][index3];
      pslice[base2 + c0] = pressure[index3];
    }

    // Set velocities to zero if rank < 3 since hydro routines are hard-coded for 3-d
    for (int comp = 0; comp < 3; ++comp) {
      const int phys_axis = enzo::axis::kCyclicMap[Axis][comp];
      Real *dst = vel_slices[comp];
      if (phys_axis == 0 || GridRank > phys_axis) {
        const Real *src = BaryonField[vel_num[phys_axis]];
        for (int c0 = 0; c0 < dim0; ++c0) {
          dst[base2 + c0] = src[grid_index(c0, c1)];
        }
      } else {
        for (int c0 = 0; c0 < dim0; ++c0) {
          dst[base2 + c0] = 0;
        }
      }
    }

    if (GravityOn) {
      for (int c0 = 0; c0 < dim0; ++c0) {
        grslice[base2 + c0] = AccelerationField[Axis][grid_index(c0, c1)];
      }
    }

    if (DualEnergyFormalism) {
      for (int c0 = 0; c0 < dim0; ++c0) {
        geslice[base2 + c0] = BaryonField[GENum][grid_index(c0, c1)];
      }
    }

    for (int n = 0; n < NumberOfColours; ++n) {
      const int col_base = (n * dim1 + c1) * dim0;
      const Real *src = BaryonField[colnum[n]];
      for (int c0 = 0; c0 < dim0; ++c0) {
        colslice[col_base + c0] = src[grid_index(c0, c1)];
      }
    }
  }

  /* Allocate scratch buffers for interpolation and fluxes */

  Real *dls = scratch.alloc<Real>(slice_elems);
  Real *drs = scratch.alloc<Real>(slice_elems);
  Real *flatten = scratch.alloc<Real>(slice_elems);
  Real *pbar = scratch.alloc<Real>(slice_elems);
  Real *pls = scratch.alloc<Real>(slice_elems);
  Real *prs = scratch.alloc<Real>(slice_elems);
  Real *ubar = scratch.alloc<Real>(slice_elems);
  Real *uls = scratch.alloc<Real>(slice_elems);
  Real *urs = scratch.alloc<Real>(slice_elems);
  Real *vls = scratch.alloc<Real>(slice_elems);
  Real *vrs = scratch.alloc<Real>(slice_elems);
  Real *gels = scratch.alloc<Real>(slice_elems);
  Real *gers = scratch.alloc<Real>(slice_elems);
  Real *wls = scratch.alloc<Real>(slice_elems);
  Real *wrs = scratch.alloc<Real>(slice_elems);
  Real *diffcoef = scratch.alloc<Real>(slice_elems);
  Real *df = scratch.alloc<Real>(slice_elems);
  Real *ef = scratch.alloc<Real>(slice_elems);
  Real *uf = scratch.alloc<Real>(slice_elems);
  Real *vf = scratch.alloc<Real>(slice_elems);
  Real *wf = scratch.alloc<Real>(slice_elems);
  Real *gef = scratch.alloc<Real>(slice_elems);
  Real *ges = scratch.alloc<Real>(slice_elems);
  Real *colf = (NumberOfColours > 0) ? scratch.alloc<Real>(col_elems) : nullptr;
  Real *colls = (NumberOfColours > 0) ? scratch.alloc<Real>(col_elems) : nullptr;
  Real *colrs = (NumberOfColours > 0) ? scratch.alloc<Real>(col_elems) : nullptr;

  /* Convert start and end indices into 1-based for Fortran */

  int is = GridStartIndex[d0] + 1;
  int ie = GridEndIndex[d0] + 1;
  int js = 1;
  int je = GridDimension[d1];
  int is_m3 = is - 3;
  int ie_p1 = ie + 1;
  int ie_p3 = ie + 3;
  int k_p1 = slice_idx + 1;

  /* If requested, compute diffusion and slope flattening coefficients */

  if (PPMDiffusionParameter != 0 || PPMFlatteningParameter != 0) {
    FORTRAN_NAME(calcdiss)(
        dslice, eslice, uslice, BaryonField[vel_num[d1]], BaryonField[vel_num[d2]], pslice,
        CellWidthTemp[d0], CellWidthTemp[d1], CellWidthTemp[d2], &GridDimension[d0],
        &GridDimension[d1], &GridDimension[d2], &is, &ie, &js, &je, &k_p1, &n_d2, &dim_p1,
        &GridDimension[0], &GridDimension[1], &GridDimension[2], &dtFixed, &Gamma,
        &PPMDiffusionParameter, &PPMFlatteningParameter, diffcoef, flatten);
  }

  /* Compute Eulerian left and right states at zone edges via interpolation */

  if (ReconstructionMethod == PPM) {
    int zero_pos_rec = 0;
#ifdef _OPENMP
    if (ConservativeReconstruction == TRUE) {
      FORTRAN_NAME(inteuler)(dslice, pslice, &GravityOn, grslice, geslice, uslice, vslice, wslice,
                             CellWidthTemp[d0], flatten, &GridDimension[d0], &GridDimension[d1],
                             &is, &ie, &js, &je, &DualEnergyFormalism, &DualEnergyFormalismEta1,
                             &DualEnergyFormalismEta2, &PPMSteepeningParameter,
                             &PPMFlatteningParameter, &ConservativeReconstruction, &zero_pos_rec,
                             &dtFixed, &Gamma, &PressureFree, dls, drs, pls, prs, gels, gers, uls,
                             urs, vls, vrs, wls, wrs, &NumberOfColours, colslice, colls, colrs);
    } else {
      g->inteuler(d0, dslice, pslice, GravityOn, grslice, geslice, uslice, vslice, wslice,
                  CellWidthTemp[d0], flatten, dls, drs, pls, prs, gels, gers, uls, urs, vls, vrs,
                  wls, wrs, NumberOfColours, colslice, colls, colrs);
    }
#else
    FORTRAN_NAME(inteuler)(dslice, pslice, &GravityOn, grslice, geslice, uslice, vslice, wslice,
                           CellWidthTemp[d0], flatten, &GridDimension[d0], &GridDimension[d1], &is,
                           &ie, &js, &je, &DualEnergyFormalism, &DualEnergyFormalismEta1,
                           &DualEnergyFormalismEta2, &PPMSteepeningParameter,
                           &PPMFlatteningParameter, &ConservativeReconstruction, &zero_pos_rec,
                           &dtFixed, &Gamma, &PressureFree, dls, drs, pls, prs, gels, gers, uls,
                           urs, vls, vrs, wls, wrs, &NumberOfColours, colslice, colls, colrs);
#endif
  }

  /* Compute Riemann problem fluxes at each zone boundary */

  switch (RiemannSolver) {
    case TwoShock:
      FORTRAN_NAME(twoshock)(dls, drs, pls, prs, uls, urs, &GridDimension[d0], &GridDimension[d1],
                             &is, &ie_p1, &js, &je, &dtFixed, &Gamma, &MinimumPressure,
                             &PressureFree, pbar, ubar, &GravityOn, grslice, &DualEnergyFormalism,
                             &DualEnergyFormalismEta1);

      FORTRAN_NAME(flux_twoshock)(
          dslice, eslice, geslice, uslice, vslice, wslice, CellWidthTemp[d0], diffcoef,
          &GridDimension[d0], &GridDimension[d1], &is, &ie, &js, &je, &dtFixed, &Gamma,
          &PPMDiffusionParameter, &DualEnergyFormalism, &DualEnergyFormalismEta1,
          &RiemannSolverFallback, dls, drs, pls, prs, gels, gers, uls, urs, vls, vrs, wls, wrs,
          pbar, ubar, df, ef, uf, vf, wf, gef, ges, &NumberOfColours, colslice, colls, colrs, colf);
      break;

    case HLL:
      FORTRAN_NAME(flux_hll)(dslice, eslice, geslice, uslice, vslice, wslice, CellWidthTemp[d0],
                             diffcoef, &GridDimension[d0], &GridDimension[d1], &is, &ie, &js, &je,
                             &dtFixed, &Gamma, &PPMDiffusionParameter, &DualEnergyFormalism,
                             &DualEnergyFormalismEta1, &RiemannSolverFallback, dls, drs, pls, prs,
                             uls, urs, vls, vrs, wls, wrs, gels, gers, df, uf, vf, wf, ef, gef, ges,
                             &NumberOfColours, colslice, colls, colrs, colf);
      break;

    case HLLC:
      FORTRAN_NAME(flux_hllc)(dslice, eslice, geslice, uslice, vslice, wslice, CellWidthTemp[d0],
                              diffcoef, &GridDimension[d0], &GridDimension[d1], &is, &ie, &js, &je,
                              &dtFixed, &Gamma, &PPMDiffusionParameter, &DualEnergyFormalism,
                              &DualEnergyFormalismEta1, &RiemannSolverFallback, dls, drs, pls, prs,
                              uls, urs, vls, vrs, wls, wrs, gels, gers, df, uf, vf, wf, ef, gef,
                              ges, &NumberOfColours, colslice, colls, colrs, colf);
      break;

    default:
      for (int index = 0; index < size; ++index) {
        df[index] = 0;
        ef[index] = 0;
        uf[index] = 0;
        vf[index] = 0;
        wf[index] = 0;
        gef[index] = 0;
        ges[index] = 0;
      }
      break;
  }

  /* Compute Eulerian fluxes and update zone-centered quantities */

  FORTRAN_NAME(euler)(dslice, eslice, grslice, geslice, uslice, vslice, wslice, CellWidthTemp[d0],
                      diffcoef, &GridDimension[d0], &GridDimension[d1], &is, &ie, &js, &je,
                      &dtFixed, &Gamma, &PPMDiffusionParameter, &GravityOn, &DualEnergyFormalism,
                      &DualEnergyFormalismEta1, &DualEnergyFormalismEta2, df, ef, uf, vf, wf, gef,
                      ges, &NumberOfColours, colslice, colf, &DensityFloor);

  /* If necessary, recompute the pressure to correctly set ge and e */

  if (DualEnergyFormalism) {
    FORTRAN_NAME(pgas2d_dual)(dslice, eslice, geslice, pslice, uslice, vslice, wslice,
                              &DualEnergyFormalismEta1, &DualEnergyFormalismEta2,
                              &GridDimension[d0], &GridDimension[d1], &is_m3, &ie_p3, &js, &je,
                              &Gamma, &MinimumPressure);
  }

  /* Check this slice against the list of subgrids (zero-based indices).
     For Axis == 1 (y-sweep), the slice coordinate is i (along idim = 0) and
     the slice second axis is k (along jdim = 2); for Axis == 0 and 2, the
     slice coordinate is along jdim and the slice second axis is along idim. */

  for (int n = 0; n < NumberOfSubgrids; ++n) {
    const int fistart =
        SubgridFluxes[n]->RightFluxStartGlobalIndex[Axis][idim] - GridGlobalStart[idim];
    const int fiend = SubgridFluxes[n]->RightFluxEndGlobalIndex[Axis][idim] - GridGlobalStart[idim];
    const int fjstart =
        SubgridFluxes[n]->RightFluxStartGlobalIndex[Axis][jdim] - GridGlobalStart[jdim];
    const int fjend = SubgridFluxes[n]->RightFluxEndGlobalIndex[Axis][jdim] - GridGlobalStart[jdim];

    const bool in_slice = (Axis == 1) ? (slice_idx >= fistart && slice_idx <= fiend)
                                      : (slice_idx >= fjstart && slice_idx <= fjend);
    if (!in_slice) {
      continue;
    }

    const int nfi = fiend - fistart + 1;
    const int s1_start = (Axis == 1) ? fjstart : fistart;
    const int s1_end = (Axis == 1) ? fjend : fiend;
    const int lface =
        SubgridFluxes[n]->LeftFluxStartGlobalIndex[Axis][Axis] - GridGlobalStart[Axis];
    const int rface =
        SubgridFluxes[n]->RightFluxStartGlobalIndex[Axis][Axis] - GridGlobalStart[Axis] + 1;

    for (int s1 = s1_start; s1 <= s1_end; ++s1) {
      const int offset = (Axis == 1) ? ((slice_idx - fistart) + (s1 - fjstart) * nfi)
                                     : ((s1 - fistart) + (slice_idx - fjstart) * nfi);
      const int lindex = s1 * dim0 + lface;
      const int rindex = s1 * dim0 + rface;

      SubgridFluxes[n]->LeftFluxes[DensNum][Axis][offset] = df[lindex];
      SubgridFluxes[n]->RightFluxes[DensNum][Axis][offset] = df[rindex];
      SubgridFluxes[n]->LeftFluxes[TENum][Axis][offset] = ef[lindex];
      SubgridFluxes[n]->RightFluxes[TENum][Axis][offset] = ef[rindex];

      SubgridFluxes[n]->LeftFluxes[vel_num[d0]][Axis][offset] = uf[lindex];
      SubgridFluxes[n]->RightFluxes[vel_num[d0]][Axis][offset] = uf[rindex];

      if (n_active[d1] > 1) {
        SubgridFluxes[n]->LeftFluxes[vel_num[d1]][Axis][offset] = vf[lindex];
        SubgridFluxes[n]->RightFluxes[vel_num[d1]][Axis][offset] = vf[rindex];
      }

      if (n_active[d2] > 1) {
        SubgridFluxes[n]->LeftFluxes[vel_num[d2]][Axis][offset] = wf[lindex];
        SubgridFluxes[n]->RightFluxes[vel_num[d2]][Axis][offset] = wf[rindex];
      }

      if (DualEnergyFormalism) {
        SubgridFluxes[n]->LeftFluxes[GENum][Axis][offset] = gef[lindex];
        SubgridFluxes[n]->RightFluxes[GENum][Axis][offset] = gef[rindex];
      }

      for (int ncolour = 0; ncolour < NumberOfColours; ++ncolour) {
        const int clindex = (s1 + ncolour * dim1) * dim0 + lface;
        const int crindex = (s1 + ncolour * dim1) * dim0 + rface;
        SubgridFluxes[n]->LeftFluxes[colnum[ncolour]][Axis][offset] = colf[clindex];
        SubgridFluxes[n]->RightFluxes[colnum[ncolour]][Axis][offset] = colf[crindex];
      }
    }
  }

  /* Copy updated 2D slice back into 3D baryon fields */

  Real *mctp_mf = nullptr;
  if (MCTracerParams.Enabled) {
    enzo::mctp::GridMCTracerBucket *mb = enzo::mctp::RankMCTracerStore::instance().find_bucket(g);
    if (mb != nullptr) {
      mctp_mf = mb->h_mass_flux[Axis];
    }
  }

  for (int c1 = 0; c1 < dim1; ++c1) {
    const int base2 = c1 * dim0;

    for (int c0 = 0; c0 < dim0; ++c0) {
      const int index3 = grid_index(c0, c1);
      BaryonField[DensNum][index3] = dslice[base2 + c0];
      BaryonField[TENum][index3] = eslice[base2 + c0];
      if (mctp_mf != nullptr) {
        mctp_mf[index3] = df[base2 + c0];
      }
    }

    for (int comp = 0; comp < 3; ++comp) {
      const int phys_axis = enzo::axis::kCyclicMap[Axis][comp];
      if (phys_axis == 0 || GridRank > phys_axis) {
        Real *dst = BaryonField[vel_num[phys_axis]];
        const Real *src = vel_slices[comp];
        for (int c0 = 0; c0 < dim0; ++c0) {
          dst[grid_index(c0, c1)] = src[base2 + c0];
        }
      }
    }

    if (DualEnergyFormalism) {
      for (int c0 = 0; c0 < dim0; ++c0) {
        BaryonField[GENum][grid_index(c0, c1)] = geslice[base2 + c0];
      }
    }

    for (int n = 0; n < NumberOfColours; ++n) {
      const int col_base = (n * dim1 + c1) * dim0;
      Real *dst = BaryonField[colnum[n]];
      for (int c0 = 0; c0 < dim0; ++c0) {
        dst[grid_index(c0, c1)] = colslice[col_base + c0];
      }
    }
  }

  return SUCCESS;
}

}  // namespace

int grid::xEulerSweep(int k, int NumberOfSubgrids, fluxes *SubgridFluxes[],
                      std::int64_t GridGlobalStart[], Real *CellWidthTemp[], int GravityOn,
                      int NumberOfColours, int colnum[], Real *pressure) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons | enzo::target::kAccel,
                        enzo::target::AccessMode::kReadWrite);
  }
  return EulerSweepImpl<0>(this, BaryonField, AccelerationField, GridRank, GridDimension,
                           GridStartIndex, GridEndIndex, dtFixed, PPMDiffusionParameter,
                           PPMFlatteningParameter, PPMSteepeningParameter, k, NumberOfSubgrids,
                           SubgridFluxes, GridGlobalStart, CellWidthTemp, GravityOn,
                           NumberOfColours, colnum, pressure);
}

int grid::yEulerSweep(int i, int NumberOfSubgrids, fluxes *SubgridFluxes[],
                      std::int64_t GridGlobalStart[], Real *CellWidthTemp[], int GravityOn,
                      int NumberOfColours, int colnum[], Real *pressure) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons | enzo::target::kAccel,
                        enzo::target::AccessMode::kReadWrite);
  }
  return EulerSweepImpl<1>(this, BaryonField, AccelerationField, GridRank, GridDimension,
                           GridStartIndex, GridEndIndex, dtFixed, PPMDiffusionParameter,
                           PPMFlatteningParameter, PPMSteepeningParameter, i, NumberOfSubgrids,
                           SubgridFluxes, GridGlobalStart, CellWidthTemp, GravityOn,
                           NumberOfColours, colnum, pressure);
}

int grid::zEulerSweep(int j, int NumberOfSubgrids, fluxes *SubgridFluxes[],
                      std::int64_t GridGlobalStart[], Real *CellWidthTemp[], int GravityOn,
                      int NumberOfColours, int colnum[], Real *pressure) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons | enzo::target::kAccel,
                        enzo::target::AccessMode::kReadWrite);
  }
  return EulerSweepImpl<2>(this, BaryonField, AccelerationField, GridRank, GridDimension,
                           GridStartIndex, GridEndIndex, dtFixed, PPMDiffusionParameter,
                           PPMFlatteningParameter, PPMSteepeningParameter, j, NumberOfSubgrids,
                           SubgridFluxes, GridGlobalStart, CellWidthTemp, GravityOn,
                           NumberOfColours, colnum, pressure);
}
